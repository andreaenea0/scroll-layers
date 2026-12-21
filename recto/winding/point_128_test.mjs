// SPDX-License-Identifier: MIT
// The One Point control follows Zeel Patel (2026). See one-point-license.md.
import {readFileSync} from "node:fs";
import {join} from "node:path";
import {inflateRawSync} from "node:zlib";
import {createHash} from "node:crypto";
import { orient, clip, smoothed, filterAt, traceContext, trace, makePlane, gridGeometry, bound, zipMembers, unpack, parseCube, readOrigin, readNpy, checksum } from "./point_128.mjs";

// Reimplementation of Zeel Patel's One Point features and paths for a
// 128-cubed input. Keep the upstream MIT notice (one-point-license.md).
function gradients(a) {
    const z=new Float32Array(a.length),y=new Float32Array(a.length),x=new Float32Array(a.length);
    for(let i=0;i<a.length;i++){
        const d=i>>14,r=(i>>7)&127,c=i&127;
        z[i]=!d ? a[i+16384]-a[i] : d===127 ? a[i]-a[i-16384] : (a[i+16384]-a[i-16384])/2;
        y[i]=!r ? a[i+128]-a[i] : r===127 ? a[i]-a[i-128] : (a[i+128]-a[i-128])/2;
        x[i]=!c ? a[i+1]-a[i] : c===127 ? a[i]-a[i-1] : (a[i+1]-a[i-1])/2;
    }
    return [z,y,x];
}

function features(ctx) {
    const a=smoothed(ctx.aligned,0.85,0.8,0.85);
    const [z,y,x]=gradients(a),p=ctx.offsets[0]%2,q=ctx.offsets[2]%4;
    function product(t) {
        const a=new Float32Array(t.length);
        for(let i=0;i<t.length;i++)a[i]=y[i]*t[i];
        return filterAt(filterAt(filterAt(a,128,1,3,q,4),128,4096,3,p,2),128,32,2);
    }
    const zz=product(z),yy=product(y),xx=product(x),loss=new Float32Array(yy.length);
    const dz=new Float32Array(yy.length),dx=new Float32Array(yy.length);
    for(let i=0;i<64;i++) for(let j=0;j<32;j++) for(let t=0;t<128;t++) {
        const k=(i*128+t)*32+j,r=(i*32+j)*128+t;
        const l=(105-a[((p+2*i)*128+t)*128+q+4*j])/50;
        loss[r]=clip(l,0,1.3);
        dz[r]=clip(-zz[k]/(yy[k]+5),-0.85,0.85);
        dx[r]=clip(-xx[k]/(yy[k]+5),-0.85,0.85);
    }
    return {loss,dz,dx};
}

function rowPath(cost, dx, base) {
    let prev=Float64Array.from(cost.subarray(0,128)), next=new Float64Array(128);
    const undo=new Int8Array(32*128);
    const path=new Int32Array(32);
    for(let j=1;j<32;j++) {
        for(let y=0;y<128;y++) {
            const k=j*128+y, offset=dx[base+k]*4;
            let best=Infinity,choice=0;
            for(let move=-4;move<=4;move++) {
                if(y-move<0 || y-move>=128) continue;
                const f=prev[y-move]+0.19*(move-offset)**2;
                if(f<best) { best=f; choice=move; }
            }
            next[y]=best+cost[k];
            undo[k]=choice;
        }
        [prev,next]=[next,prev];
    }
    for(let i=1;i<128;i++) if(prev[i]<prev[path[31]])path[31]=i;
    for(let j=31;j>0;j--) path[j-1]=path[j]-undo[j*128+path[j]];
    return path;
}

function control(ctx,f,joint) {
    const {loss,dz,dx}=f;
    const [z,y,x]=ctx.offsets, iz=z>>1, ix=x>>2;
    const cost=loss.slice(iz*4096,(iz+1)*4096),a=new Int32Array(64*32);
    for(let t=0;t<128;t++)cost[ix*128+t]+=0.6*(t-y)**2;
    const init=rowPath(cost,dx,iz*4096);
    for(let k=0;k<4096;k++)cost[k]=loss[iz*4096+k]+0.1*((k%128)-init[k>>7])**2;
    a.set(rowPath(cost,dx,iz*4096),iz*32);
    for(const step of [1,-1])for(let i=iz+step;i>=0&&i<64;i+=step) {
        for(let j=0;j<32;j++){
            const l=(i-step)*32+j, last=a[l], est=last+step*2*dz[l*128+last];
            let best=Infinity;
            for(let t=0;t<128;t++){
                const v=t-est,k=j*128+t;
                cost[k]=Math.abs(v)>2.6 ? 1e5 : loss[i*4096+k]+0.22*v*v;
                if(cost[k]<best){a[i*32+j]=t;best=cost[k];}
            }
        }
        if(joint)a.set(rowPath(cost,dx,i*4096),i*32);
    }
    const smooth=filterAt(filterAt(a,64,32,0.7),32,1,0.55);
    const data=smooth.subarray((iz%2)*32);
    return gridGeometry(data,ctx.axes,ctx.offsets,z%4,x%4,2,4,64,32,2);
}

// Exact squared distance from a 3D point to a triangle, in an orthogonal
// coordinate frame with depth last. Outside the face, try all three edges.
function line2(x,y,z,a,b,c) {
    const t=clip((x*a+y*b+z*c)/(a*a+b*b+c*c),0,1);
    return (x-a*t)**2+(y-b*t)**2+(z-c*t)**2;
}

function tri2(x,y,z,a,b,c,d,e,f) {
    const s=a*a+b*b+c*c,r=a*d+b*e+c*f,t=d*d+e*e+f*f;
    const u=a*x+b*y+c*z,v=d*x+e*y+f*z;
    const det=s*t-r*r, p=(u*t-v*r)/det, q=(v*s-u*r)/det;
    if(p>=0 && q>=0 && p+q<=1) return (x-a*p-d*q)**2+(y-b*p-e*q)**2+(z-c*p-f*q)**2;
    return Math.min(line2(x,y,z,a,b,c),line2(x,y,z,d,e,f),line2(x-a,y-b,z-c,d-a,e-b,f-c));
}

function measure(g, p) {
    const data=[g.z,g.y,g.x],axes=g.axes,depth=data[axes[1]];
    const [u,v,w]=[p[axes[0]]-data[axes[0]][0],p[axes[2]]-data[axes[2]][0],p[axes[1]]];
    let best=Infinity, safe=Infinity;
    for(let i=Math.max(0,Math.ceil((u-8)/4)-1);i<=Math.min(g.h-2,Math.floor((u+8)/4));i++){
        for(let j=Math.max(0,Math.ceil((v-8)/4)-1);j<=Math.min(g.w-2,Math.floor((v+8)/4));j++){
            const k=i*g.w+j;
            const y=depth[k],a=depth[k+g.w]-y,b=depth[k+1]-y,c=depth[k+g.w+1]-y;
            const x=u-i*4, z=v-j*4, d=w-y;
            const v2=Math.min(tri2(x,z,d,4,0,a,4,4,c),tri2(x,z,d,0,4,b,4,4,c));
            best=Math.min(best,v2);
            if(Math.max(a*a,b*b,(a-c)**2,(b-c)**2)<=20) safe=Math.min(safe,v2);
        }
    }
    return [best,safe];
}

function pointScores(g,points,seed) {
    const all=[0,0,0,0,0,0],ink=[0,0,0,0,0,0],outer=[0,0,0,0,0,0];
    const add=(a,b,s)=>{
        a[0]++; if(b<=1)a[1]++; if(b<=4)a[2]++; if(b<=16)a[3]++;
        if(b>64)a[4]++; if(s<=4)a[5]++;
    };
    for(const p of points) {
        const r=(seed[0]-p[0])**2+(seed[1]-p[1])**2+(seed[2]-p[2])**2;
        if(r<16**2 || r>56**2) continue;
        const [b,s]=measure(g,p);
        add(all,b,s);
        if(p[3])add(ink,b,s);
        if(r>=40**2)add(outer,b,s);
    }
    const a=[g.z,g.y,g.x][g.axes[1]],iz=seed[g.axes[0]]>>2,ix=seed[g.axes[2]]>>2;
    const anchor=Math.abs(a[iz*g.w+ix]-seed[g.axes[1]]);
    let steep=0,longest=0;
    for(let i=0;i<g.h;i++)for(let j=0;j<g.w;j++) {
        const k=i*g.w+j;
        for(const t of [j?1:0,i?g.w:0]) if(t){
            const r=Math.sqrt(16+(a[k]-a[k-t])**2);
            if(r>6)steep++;
            longest=Math.max(longest,r);
        }
    }
    return {all,ink,outer,steep,longest,anchor};
}

import {position, correct, surfaceAt, selectSurface, suggest} from "./point_marks.mjs";

const cases=[
    "PHerc0009B_c54_34_33",
    "PHerc0009B_c56_31_27",
    "PHerc0139_c26_22_17",
    "PHerc0139_c29_20_30",
    "PHerc0500P2_c40_14_11",
    "PHerc0500P2_c45_15_15",
    "PHerc0814_c29_26_13",
    "PHerc0814_c30_29_15"
];

function select(cube) {
    const sup=parseCube(cube.sup), ink=parseCube(cube.ink);
    let seed, dist=Infinity;
    const points=[];
    for (let i=0;i<sup.length;i++) {
        if (ink[i]>sup[i] || sup[i]>1) throw Error("Expected nested binary masks");
        if (!sup[i]) continue;
        const z=i>>14, y=(i>>7)&127, x=i&127;
        points.push([z,y,x,ink[i]]);
        const r=(z-63.5)**2+(y-63.5)**2+(x-63.5)**2;
        if(!ink[i] && r<dist) {
            seed=[z,y,x];
            dist=r;
        }
    }
    return {seed,points};
}

function compare(cube) {
    const {seed,points}=select(cube);
    const ct=parseCube(cube.ct);
    const ctx=orient(ct,seed), f=features(ctx);
    const score=g=>pointScores(g,points,seed);
    return {
        seed,axes:ctx.axes,
        plane:score(makePlane(ctx)),
        independent:score(control(ctx,f,false)),
        joint:score(control(ctx,f,true)),
        patch:score(traceContext(ctx))
    };
}

function benchmark(bytes,inflate) {
    const zip=zipMembers(bytes), cube={};
    for (const key of ["ct","sup","ink"]) cube[key]=unpack(zip.get(key+".npy"),inflate);
    return compare(cube);
}

function check() {
    const assert=(ok,msg)=>{ if(!ok)throw Error(msg); };
    const obs=[32,65,57];
    for(let d=0;d<3;d++) {
        const a=new Uint8Array(128**3);
        for(let i=0;i<a.length;i++){
            const l=d===0 ? i>>14 : d===1 ? (i>>7)&127 : i&127;
            a[i]=Math.round(70+120*Math.exp(-0.5*((l-obs[d]-2)/2.5)**2));
        }
        const c=orient(a,obs), plane=makePlane(c);
        assert(c.axes[1]===d,"axis");
        assert(measure(plane,obs)[0]===0,"center");
        const p=obs.slice();p[d]+=3;
        assert(measure(plane,p)[0]===9,"distance");
        if(d!==1)continue;
        const g=traceContext(c);
        const info=pointScores(g,[],obs);
        assert(info.anchor===0 && info.steep===0,"seed or slope");
        const depth=[g.z,g.y,g.x][d];
        assert(depth.every(x=>Math.abs(x-obs[d])<1.6),"plane drift");
        const f=features(c);
        for(const m of [true,false]){
            const a=control(c,f,m);
            assert(a.w===32 && a.h===32 && Number.isFinite(measure(a,obs)[0]),"control");
        }
    }
    const a=Float64Array.from({length:4096},(_,i)=>60+80*Math.sin(i));
    const b=bound(a,obs),k=(obs[0]>>1)*64+(obs[2]>>1);
    assert(b[k]===obs[1],"bound seed");
    for(let i=0;i<4096;i++){
        if(i&63) assert(Math.abs(b[i]-b[i-1])<=2.220001,"column bound");
        if(i>=64) assert(Math.abs(b[i]-b[i-64])<=2.220001,"row bound");
    }
    assert(checksum(Uint8Array.from([49,50,51,52,53,54,55,56,57]))===0xcbf43926,"CRC32");
    return "Geometry and input checks passed";
}

function replay(cube,mode="disagreement") {
    const {seed,points}=select(cube);
    const ctx=orient(parseCube(cube.ct),seed);
    const patch=traceContext(ctx),joint=control(ctx,features(ctx),true),plane=makePlane(ctx);
    const [row,dep,col]=ctx.axes;
    const marks=[seed],requested=[seed],steps=[];
    for(let t=0;t<4;t++) {
        const site=suggest(patch,mode==="disagreement"?joint:patch,requested);
        if(!site)break;
        const q=site.point;
        let next=null,best=12.000001;
        for(const p of points) {
            if(p[3])continue;
            const distance=Math.hypot(p[row]-q[row],p[col]-q[col]);
            if (distance>=best || !position(patch,p))continue;
            if(marks.some(b=>Math.hypot(b[row]-p[row],b[col]-p[col])<16))continue;
            best=distance;next=p.slice(0,3);
        }
        steps.push({q,disagreement:site.gap,hit:!!next});
        requested.push(q);
        if(next)marks.push(next);
    }
    const held=points.filter(p=>marks.every(q=>(q[0]-p[0])**2+(q[1]-p[1])**2+(q[2]-p[2])**2>=256));
    const methods={patch,joint,plane};
    const out={count:marks.length,steps,scores:{}};
    for(const [name,base] of Object.entries(methods)){
        out.scores[name]=[];
        for(let n=1;n<=5;n++) {
            const g=correct(base,marks.slice(0,n));
            out.scores[name].push(pointScores(g,held,seed));
        }
    }
    out.scores.selected=[];
    for (let i=1;i<=5;i++) {
        const {grid}=selectSurface(patch,joint,plane,marks.slice(0,i));
        out.scores.selected.push(pointScores(grid,held,seed));
    }
    return out;
}

function anchorAnalysis(bytes,inflate) {
    const z=zipMembers(bytes),cube={};
    for(const key of ["ct","sup","ink"])cube[key]=unpack(z.get(key+".npy"),inflate);
    return replay(cube);
}

function testMarks() {
    const offsets=[64,64,64],axes=[0,1,2],slope=[0,0];
    const g=makePlane({axes,offsets,slope}), h=makePlane({axes,offsets,slope:[0.2,0.07]});
    const marks=[offsets,[91,69,55],[100,70,83]];
    const {grid,weights}=selectSurface(g,h,g,marks);
    for(const p of marks){
        if(Math.abs(surfaceAt(grid,p)-p[1])>1e-4)throw Error("A correction missed a mark");
    }
    const a=suggest(g,h,[offsets]);
    if(!a || a.gap<2 || weights[1]<=weights[0])throw Error("Expected a second opinion");
    let failed=false;
    try{correct(g,[offsets,[64,80,64]]);}catch{failed=true;}
    if(!failed)throw Error("Ambiguous projected clicks");
    for(const depth of [0,127]){
        const p=[93,depth,58];
        const target=correct(g,[offsets,p]);
        if(Math.abs(surfaceAt(target,p)-depth)>0.001)throw Error("Subcell mark near face");
    }
    return "Mark checks passed";
}

const expected=[
    "8bcf76f39a08439125f692921946d1a5f6574c8d",
    "25929beebea7585ccb1ef08e33b5ffc0e76a14d2",
    "28e5342319a77cea466e14838f106cd49ac6b8d6",
    "c0c5f0e392b724d9a3b6220acc683167191b123a",
    "9c50c5683d9ee17fa3d5bbdf9b24b1c7e2924b8c",
    "7a59f74fe5667c9c8fe2be14ee51ffa370cd246d",
    "8cc9c6a87a2cc01676aea46950c1a15ba729c402",
    "885d0d54e91e0e92956fd6ddb2adf6fce2a8b1ee"
];
const [folder,section="all"]=process.argv.slice(2);
if (folder==="--test") {
    console.log(check(),testMarks());
} else if (folder && ["first","rest","all"].includes(section)) {
    const results={};
    for (let i=0;i<cases.length;i++) {
        if ((section==="first" && i>=2) || (section==="rest" && i<2)) continue;
        const path=join(folder,cases[i]+".npz");
        const bytes=readFileSync(path);
        const sha=createHash("sha1").update("blob "+bytes.length+"\0").update(bytes).digest("hex");
        if (sha!==expected[i]) throw Error("Input differs from pinned release: "+cases[i]);
        const run=process.argv[4]==="--marks" ? anchorAnalysis : benchmark;
        results[cases[i]]=run(bytes,(b,n)=>inflateRawSync(b,{maxOutputLength:n}));
    }
    console.log(JSON.stringify(results,null,2));
} else {
    throw Error("Use --test or pass a directory of original NPZ samples and first, rest or all");
}
