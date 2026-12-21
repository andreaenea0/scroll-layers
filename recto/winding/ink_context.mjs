// SPDX-License-Identifier: MIT
import { zipMembers, unpack, filterAt } from "./point_128.mjs";

const W=1536,H=1152,N=W*H;

function readArray(bytes,key,inflate,format) {
    const file=zipMembers(bytes).get(key+".npy");
    const a=unpack(file,inflate);
    if(a.shape.length!==2||a.shape[0]!==H||a.shape[1]!==W||a.dtype!==format)
        throw Error("Unexpected "+key+" array");
    if (format==="|b1" && a.data.length===N)return a.data;
    if (format!=="<f4" || a.data.length!==4*N)throw Error("Expected float32 scores");
    const data=a.data.byteOffset%4?a.data.slice():a.data;
    const logits=new Float32Array(data.buffer,data.byteOffset,N);
    if(!logits.every(Number.isFinite))throw Error("Nonfinite logits");
    return logits;
}

function readLabels(bytes,inflate) {
    const certainty=readArray(bytes,"certainty",inflate,"|b1");
    const ink=readArray(bytes,"ink",inflate,"|b1");
    const inside=[],gaps=Array.from({length:12},()=>[]);
    for(let i=0;i<12;i++){
        const origin=(Math.floor(i/4)*384+64)*W+i%4*384+64;
        for(let r=0;r<256;r++)for(let c=0;c<256;c++){
            const k=origin+W*r+c;
            if(certainty[k]){inside.push(k);gaps[i].push(k);}
        }
    }
    return {ink,inside,gaps};
}

function gaussian(a,sigma=4) {
    return filterAt(filterAt(a,H,W,sigma),W,1,sigma);
}

function evaluate(v,indices,ink) {
    const n=indices.length;
    let pos=0;
    for(const k of indices)pos+=ink[k];
    const neg=n-pos;
    if(!pos||!neg)return {ink:pos,background:neg,ap:null,recall:null};
    const order=Uint32Array.from(indices);
    order.sort((i,j)=>v[j]-v[i]);
    let area=0,tp=0,hits=0,falseHits=0,threshold=null;
    for(let i=0;i<n;){
        const level=v[order[i]],old=tp;
        if(!Number.isFinite(level))throw Error("Nonfinite score");
        do {tp+=ink[order[i++]];}while(i<n&&v[order[i]]===level);
        area+=(tp-old)*tp/i;
        if(i-tp<=neg*0.05){hits=tp;falseHits=i-tp;threshold=level;}
    }
    return {ink:pos,background:neg,hits,false:falseHits,ap:area/pos,recall:hits/pos,threshold};
}

function assess(a,{ink,inside,gaps},detail=false) {
    const all=evaluate(a,inside,ink);
    if(detail)all.gaps=gaps.map(g=>evaluate(a,g,ink));
    return all;
}

// Extended edges are reflected at the nearest half-pixel.
function box(a,w,h,r) {
    if(r<=0)return a;
    if(r>=Math.min(w,h))throw Error("Filter exceeds field");
    const tmp=new Float32Array(w*h),out=new Float32Array(w*h);
    for(let axis=0;axis<2;axis++) {
        const input=axis?tmp:a,output=axis?out:tmp,n=axis?h:w,m=axis?w:h;
        const denominator=2*r+1;
        for(let i=0;i<m;i++){
            const start=i*n;
            let sum=0;
            for(let u=-r;u<=r;u++)sum+=input[start+(u<0?-u-1:u)];
            for(let j=0;j<n;j++){
                output[j*m+i]=sum/denominator;
                const p=j-r,q=j+r+1;
                sum+=input[start+(q>=n?2*n-q-1:q)] - input[start+(p<0?-p-1:p)];
            }
        }
    }
    return out;
}
function smooth(a,r,w=W,h=H) {
    let v=a;
    for(let pass=0;pass<3;pass++)v=box(v,w,h,r);
    return v;
}

// Preserve the original pixels separately. This field measures regional support.
function bounded(logits,w=W,h=H) {
    if(!(logits instanceof Float32Array)||logits.length!==w*h||
       !Number.isInteger(w)||!Number.isInteger(h)||Math.min(w,h)<64||
       !logits.every(Number.isFinite))throw Error("Check logit raster");
    const local=smooth(logits,5,w,h);
    for(let i=0;i<local.length;i++)local[i]=Math.min(0.6,Math.max(-1,local[i]));
    return smooth(local,27,w,h);
}

// Expose the context image separately. Its units are logits.
// A value has a spatial neighborhood, not a sharp stroke boundary.
function region(logits,w=W,h=H) {
    if(!(logits instanceof Float32Array)||logits.length!==w*h||
       !Number.isInteger(w)||!Number.isInteger(h)||Math.min(w,h)<64||
       !logits.every(Number.isFinite))throw Error("Check logit raster");
    return smooth(logits,27,w,h);
}

function experiment(get,inflate) {
    const stacks={};
    for(const name of ["guided","harmonic","villa","published"]) {
        const a=readArray(get(name),"logits",inflate,"<f4");
        stacks[name]={original:gaussian(a),region:region(a),bounded:bounded(a)};
    }
    const labels=readLabels(get("labels"),inflate),out={};
    for(const [name,stack] of Object.entries(stacks)) {
        const result=out[name]={};
        for(const [key,map] of Object.entries(stack))result[key]=assess(map,labels,true);
    }
    return out;
}

function check() {
    const a=Float32Array.from({length:64*64},(_,i)=>i/4096);
    const b=region(a,64,64),c=region(a.slice().reverse(),64,64).reverse();
    if(b.some((v,i)=>Math.abs(v-c[i])>2e-6))throw Error("Reflected edges");
    const constant=new Float32Array(68*65).fill(2);
    if(region(constant,68,65).some(v=>v!==2))throw Error("Constant raster");
    const tiny=evaluate([2,1,1,0],[0,1,2,3],[1,1,0,0]);
    if(tiny.hits!==1||tiny.false!==0||Math.abs(tiny.ap-5/6)>1e-8)throw Error("Tied groups");
    const mask=new Uint8Array(N);
    for(let i=0;i<12;i++){
        for(let r=64;r<320;r++)for(let c=64;c<320;c++)
            mask[(Math.floor(i/4)*384+r)*W+(i%4)*384+c]=1;
    }
    if(mask.reduce((v,k)=>v+k,0)!==786432)throw Error("Gap area");
    return "Regional ink checks passed";
}

export { region, bounded, gaussian, readArray, readLabels, evaluate, assess, experiment, check };
