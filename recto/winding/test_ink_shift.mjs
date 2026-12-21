import {makeIndex, materialize, sampleDepth, walk, preview, evaluate} from "./ink_shift.mjs";

function testGeometry() {
    const assert = (ok, msg) => { if (!ok) throw Error(msg); };
    const close = (x,y) => Math.abs(x-y) < 1e-5;
    const surface = (w,h,fx,fy,fz,pitch) => {
        const f = fn => Float32Array.from({length:w*h}, (_,k) => fn(k%w, Math.floor(k/w)));
        return {w,h,x:f(fx),y:f(fy),z:f(fz),scale:[1/pitch,1/pitch]};
    };
    const base = surface(5,5,i=>8+4*i,(_,j)=>12+4*j,()=>31,4);
    const changed = surface(17,17,(i,j)=>8+j,i=>28-i,()=>32.5,1);
    const frame = {w:16,h:16,x:0,y:0};
    const data = Float32Array.from({length:256},(_,k)=>k);
    const maps = [data, data.map(a=>a+1), data.map(a=>a+2)];
    const result = walk(base,changed,frame,frame,null,3,(x,y,hit,d)=>{
        assert(close(d,1.5), "wrong normal direction");
        assert(close(sampleDepth(maps,16,hit,0,d), y + (15-x)*16 + 1.5), "depth interpolation");
    });
    assert(result.support===256 && result.overlap===225, "common interior");
    const id = makeIndex(base,1);
    assert(id.find(16,16,30.5) && !id.find(16,16,33), "distance cap");
    const damaged = {...base, z:base.z.slice()};
    damaged.z[12] = -1;
    assert(!makeIndex(damaged,1).find(16,20,31), "an empty quad must remain empty");
    const bent = surface(4,4,i=>10+6*i,(_,j)=>11+6*j,(i,j)=>16+i*j*0.5,6);
    const queries = makeIndex(bent,3);
    const dense = materialize(bent);
    assert(dense.w===19 && dense.h===19, "unit grid");
    for (let k=0;k<16;k++) {
        const x = k+0.5, y = 16.5-k, z = 16 + x*y/72;
        const p = queries.find(10+x,11+y,z);
        assert(p && close(p.u,x/6) && close(p.v,y/6) && close(p.offset,0), "curved chart");
    }
    const skew = {...base,x:base.x.slice()};
    skew.x[12] += 40;
    assert(makeIndex(skew).rejected===4, "overlong edges");
    const folded = {...base,x:base.x.map(()=>1)};
    assert(!makeIndex(folded).find(1,16,31), "singular cell");
    return "Geometry checks passed";
}

function testPreview() {
    const grid = z => ({w:2,h:2,scale:[0.0625,0.0625],
        x:[10,26,10,26],y:[20,20,36,36],z:[z,z,z,z]});
    const frame = {w:16,h:16,x:0,y:0};
    const make = d => Uint8Array.from({length:256},(_,i)=>50+10*d+Math.floor(i/2));
    const planes = [-4,-3,-2,-1,0,1,2].map(make);
    const a=preview(grid(30),grid(31.5),frame,frame,null,planes,-4);
    if (a.census.overlap!==225 || a.mask[0]!==255 || a.scores[0]!==65 ||
        a.mask[255]!==0 || !Number.isNaN(a.scores[255])) throw Error("Bad preview");
    const b=preview(grid(30),grid(35),frame,frame,null,planes,-4);
    if (b.mask[3]!==127 || b.scores[3]!==71) throw Error("Missing depth flag");
    const result=evaluate(grid(30),grid(31.5),frame,frame,null,planes,planes[3],make(1.5),16);
    const {shift,zero}=result.results.all;
    if (shift.n!==225 || shift.rmse>1e-10 || Math.abs(shift.pearson-1)>1e-10 ||
        Math.abs(zero.rmse-15/255)>1e-10 || shift.dice!==1) throw Error("Bad score");
    return "Preview checks passed";
}

console.log(testGeometry());
console.log(testPreview());
