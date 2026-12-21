// SPDX-License-Identifier: MIT
// Score a single unrotated ink map and generate a pre-budgeted reading queue.
import { readTiff } from "./shift_tiff.mjs";
import { checksum, zipMembers } from "./point_128.mjs";

const SIDE=384, BLOCK=8, STEP=32, BUDGET=[5,10,20,40];
const sources={
    archive:"https://github.com/nerln/rapido/blob/cb52f40cc8d666db0f8efe3a3fde43d17b756fa5/evidence/focus/references/343.zip",
    boxes:"https://github.com/Nieuwlaar/pherc343-first-letters/blob/e8370f1f88a211166056df62ea6fcfffe4a1063e/inputs/concat_w047-w048_R5B2_z9500-11000_letter_boxes.json"
};

function load343(archive, inflate) {
    const z=zipMembers(archive);
    function get(key,crc) {
        const f=z.get("343."+key+".tif");
        if(!f || f.size!==17203322 || f.crc!==crc)throw Error("Check original TIFF release");
        const t=f.method===0?f.bytes:inflate(f.bytes,f.size);
        if(t.length!==f.size||checksum(t)!==f.crc)throw Error("Bad archive member");
        const {data,w,h}=readTiff(t);
        if(!(data instanceof Uint8Array)||w!==6720||h!==2560)throw Error("Expected 6720 by 2560 byte map");
        return data;
    }
    const map=get("after",2563475586),ct=get("ct1",1110000853);
    const mask=new Uint8Array(ct.length);
    // One bilinear mesh cell contributes 20 by 20 image pixels.
    let cells=0;
    for(let i=0;i<2560;i+=20)for(let j=0;j<6720;j+=20) {
        let present=false;
        for(let r=0;r<20&&!present;r++)for(let c=0;c<20;c++){
            if(ct[(i+r)*6720+j+c]) {present=true;break;}
        }
        if(!present)continue;
        cells++;
        for(let r=0;r<20;r++){
            const start=(i+r)*6720+j;
            mask.fill(1,start,start+20);
        }
    }
    if(cells!==27089)throw Error("Unexpected support");
    return {map,mask,w:6720,h:2560};
}

function blur(a,w,h,sigma,zero=false) {
    const radius=Math.round(4*sigma),k=new Float64Array(radius+1);
    let s=0;
    for(let i=0;i<=radius;i++){
        k[i]=Math.exp(-0.5*(i/sigma)**2);
        s+=(i===0?1:2)*k[i];
    }
    for(let i=0;i<=radius;i++)k[i]/=s;
    const tmp=new Float64Array(a.length),out=new Float64Array(a.length);
    function axis(input,output,n,step) {
        for(let p=0;p<a.length;p++){
            let sum=k[0]*input[p];
            const x=Math.floor(p/step)%n;
            for(let d=1;d<=radius;d++){
                if(x>=d)sum+=k[d]*input[p-d*step];
                else if(!zero)sum+=k[d]*input[p+(d-2*x-1)*step];
                if(x+d<n)sum+=k[d]*input[p+d*step];
                else if(!zero)sum+=k[d]*input[p+(2*(n-x)-d-1)*step];
            }
            output[p]=sum;
        }
    }
    axis(a,tmp,h,w);axis(tmp,out,w,1);
    return out;
}

function pool(a,mask,w,h) {
    if(!(a instanceof Uint8Array) || !(mask instanceof Uint8Array) || !Number.isInteger(w) ||
        !Number.isInteger(h) || a.length!==w*h || mask.length!==a.length ||
        Math.min(w,h)<SIDE || w%BLOCK || h%BLOCK)throw Error("Check map, binary mask and size");
    const width=w/BLOCK,height=h/BLOCK;
    const raw=new Float64Array(width*height),avail=new Float64Array(raw.length);
    let area=0;
    for(let y=0;y<height;y++)for(let x=0;x<width;x++){
        const key=y*width+x;
        let sum=0,count=0;
        for(let i=0;i<BLOCK;i++) {
            const row=(y*BLOCK+i)*w+x*BLOCK;
            for(let j=0;j<BLOCK;j++) if(mask[row+j]) {
                if(mask[row+j]!==1)throw Error("Use a zero-one mask");
                sum+=a[row+j];count++;
            }
        }
        avail[key]=count/(BLOCK*BLOCK);
        raw[key]=sum/(255*BLOCK*BLOCK);
        area+=count;
    }
    return {raw,avail,width,height,area};
}

function bendField(ink,w,h) {
    // Multiple nonparallel edges carry more weight than one long straight ridge.
    const soft=blur(ink,w,h,0.95);
    const xx=new Float64Array(ink.length),yy=new Float64Array(ink.length),xy=new Float64Array(ink.length);
    for(let i=1;i<h-1;i++)for(let j=1;j<w-1;j++){
        const p=i*w+j,u=soft[p+1]-soft[p-1],v=soft[p+w]-soft[p-w];
        xx[p]=u*u;yy[p]=v*v;xy[p]=u*v;
    }
    const x=blur(xx,w,h,3.8),z=blur(xy,w,h,3.8),y=blur(yy,w,h,3.8);
    const out=new Float64Array(x.length);
    for(let i=0;i<x.length;i++){
        const total=x[i]+y[i],minor=Math.max(0,total-Math.hypot(x[i]-y[i],2*z[i]))/2;
        const diversity=2*minor/(total+1e-8);
        out[i]=(1-Math.exp(-Math.sqrt(minor)/0.045))*(0.25+0.75*diversity);
    }
    return out;
}

function means(a,w,h,points) {
    const d=w+1,t=new Float64Array(d*(h+1));
    for(let i=0;i<h;i++){
        let s=0;
        for(let j=0;j<w;j++){
            s+=a[i*w+j];t[(i+1)*d+j+1]=s+t[i*d+j+1];
        }
    }
    const r=SIDE/(2*BLOCK);
    return Float64Array.from(points,([y,x])=>{
        const i=(y/BLOCK-r)*d,j=(y/BLOCK+r)*d,u=x/BLOCK-r,v=x/BLOCK+r;
        return (t[j+v]-t[i+v]-t[j+u]+t[i+u])/(4*r*r);
    });
}

function priority(field,w,h,centers) {
    const locality=blur(field,w,h,0.27*SIDE/BLOCK,true);
    const sums=means(field,w,h,centers);
    return Float64Array.from(centers,([y,x],i)=>{
        const k=y/BLOCK*w+x/BLOCK;
        const center=(locality[k]+locality[k-1]+locality[k-w]+locality[k-w-1])/4;
        return 0.55*center+0.45*sums[i];
    });
}

function plan(map,mask,w,h) {
    const {raw,avail,width,height,area}=pool(map,mask,w,h);
    const all=[];
    for(let y=SIDE/2;y<=h-SIDE/2;y+=STEP)
        for(let x=SIDE/2;x<=w-SIDE/2;x+=STEP)
            if(mask[y*w+x])all.push([y,x]);
    const covered=means(avail,width,height,all);
    const centers=all.filter((_,i)=>covered[i]>=0.5);
    if(!centers.length)throw Error("No usable windows");
    const ink=raw.map(x=>x*x/(x+0.15));
    const near=blur(ink,width,height,0.065*SIDE/BLOCK);
    const cap=near.map((v,k)=>(1-Math.exp(-v/0.32))*avail[k]);
    const shape=bendField(ink,width,height);
    const bend=shape.map((v,k)=>v*avail[k]);
    const scores={
        intensity:means(raw,width,height,centers),
        dense:means(raw.map(x=>x*x),width,height,centers),
        scout:priority(cap,width,height,centers),
        bends:priority(bend,width,height,centers)
    };
    return {area,centers,scores,sizes:BUDGET.map(p=>Math.floor(area*p/(100*SIDE*SIDE)))};
}

function rank(centers,score,n) {
    if(n===0)return [];
    const order=Array.from(centers.keys()).sort((i,j)=>score[j]-score[i]||i-j);
    const selected=[];
    for(const k of order) {
        const [y,x]=centers[k];
        if(selected.every(([a,b])=>Math.max(Math.abs(y-a),Math.abs(x-b))>=SIDE)){
            selected.push([y,x]);
            if(selected.length===n)break;
        }
    }
    return selected;
}

function queue({centers,scores,sizes},method="bends") {
    if(!Object.hasOwn(scores,method))throw Error("Unknown ranking");
    return rank(centers,scores[method],sizes.at(-1));
}
function hitCounts(centers,boxes,dy=0,dx=0) {
    let center=0,half=0;
    for(const [x0,y0,x1,y1] of boxes){
        const x=(x0+x1)/2+dx,y=(y0+y1)/2+dy;
        const r=SIDE/2,area=(x1-x0)*(y1-y0);
        let hit=false,overlap=false;
        for(const [v,u] of centers) {
            if(x>=u-r && x<u+r && y>=v-r && y<v+r)hit=true;
            const a=Math.max(0,Math.min(x1+dx,u+r)-Math.max(x0+dx,u-r));
            const b=Math.max(0,Math.min(y1+dy,v+r)-Math.max(y0+dy,v-r));
            if(a*b>=area*0.5)overlap=true;
        }
        if(hit)center++;
        if(overlap)half++;
    }
    return [center,half];
}

function rankings(p) {
    const orders={};
    for(const m of Object.keys(p.scores))orders[m]=queue(p,m);
    // Fisher-Yates orderings using a deterministic xorshift32 generator.
    let state=41343;
    function random() {
        state^=state<<13;state^=state>>>17;state^=state<<5;
        return (state>>>0)/4294967296;
    }
    const nulls=[];
    for(let i=0;i<250;i++) {
        const a=p.centers.slice();
        for(let j=a.length-1;j>0;j--){
            const k=Math.floor(random()*(j+1));[a[j],a[k]]=[a[k],a[j]];
        }
        const order=[];
        for(const [y,x] of a){
            if(order.every(([cy,cx])=>Math.max(Math.abs(cy-y),Math.abs(cx-x))>=SIDE)){
                order.push([y,x]);
                if(order.length===p.sizes.at(-1))break;
            }
        }
        nulls.push(order);
    }
    return {orders,nulls};
}

function compare(p,visits,boxes) {
    if(!Array.isArray(boxes)||boxes.length!==18||boxes.some(b=>!Array.isArray(b)||
        b.length!==4||!b.every(Number.isFinite)||b[0]<0||b[1]<0||
        b[2]>6720||b[3]>2560||b[2]<=b[0]||b[3]<=b[1]))throw Error("Check 18 native boxes");
    const result={area:p.area,windows:p.centers.length,sites:boxes.length,side:SIDE,
        percents:BUDGET,budgets:p.sizes,methods:{},random250:[]};
    for(const [method,list] of Object.entries(visits.orders)) {
        const counts=p.sizes.map(n=>hitCounts(list.slice(0,n),boxes));
        const values=[];
        for(const y of [-0.5,0,0.5])for(const x of [-0.5,0,0.5])
            values.push(hitCounts(list.slice(0,p.sizes[2]),boxes,y,x)[0]);
        result.methods[method]={counts,used:p.sizes.map(n=>Math.min(list.length,n)),
             center_range_at_20:[Math.min(...values),Math.max(...values)]};
    }
    for(const n of p.sizes){
        const hits=visits.nulls.map(q=>hitCounts(q.slice(0,n),boxes)[0]).sort((a,b)=>a-b);
        result.random250.push({mean:hits.reduce((x,y)=>x+y,0)/hits.length,
            q05_50_95:[0.05,0.50,0.95].map(q=>hits[Math.floor(q*(hits.length-1))])});
    }
    return result;
}

function selfTest() {
    const w=768,h=768,map=new Uint8Array(w*h),mask=new Uint8Array(w*h).fill(1);
    for(let i=0;i<96;i++)for(let j=0;j<90;j++)
        if(i<11||j<14||i>81||j>76)map[(i+100)*w+90+j]=255;
    const p=plan(map,mask,w,h),[first]=queue(p);
    if(p.area!==w*h||p.sizes[3]!==1||first.some(v=>v>318))throw Error("Missed synthetic corners");
    if(rank([[200,200],[202,211],[200,584]],[2,1,1],2).length!==2)throw Error("Check touching windows");
    const b=[[0,0,1,1],[383,0,385,1],[10,380,14,385],[400,400,410,410]];
    const [center,half]=hitCounts([[192,192]],b);
    if(center!==2||half!==3)throw Error("Check half-open convention");
    if(!means(new Float64Array(48*48).fill(1),48,48,[[192,192]]).every(v=>v===1))
        throw Error("Bad area");
    return "Scout map checks passed";
}

export {load343,plan,queue,rank,rankings,compare,hitCounts,selfTest,sources,SIDE,BUDGET};
