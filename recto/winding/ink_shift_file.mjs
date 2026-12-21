import {readFileSync, writeFileSync, mkdirSync} from "node:fs";
import {resolve, dirname} from "node:path";
import {inflateSync} from "node:zlib";
import {materialize, preview, evaluate} from "./ink_shift.mjs";
import {readTiff, writeTiff} from "./shift_tiff.mjs";

function readGrid(base, bytes, json, inflate) {
    const meta = json(base+"/meta.json");
    const ids=[meta.coordinates?.volume_uuid,meta.volume_uuid,meta.volume].filter(v=>v!=null);
    if (new Set(ids).size>1) throw Error("Conflicting volume IDs");
    const g = {scale:meta.scale,volume:ids[0]};
    for (const factor of [meta.coordinates?.scale_factor,meta.scale_factor]) {
        if (factor!=null && factor!==1) throw Error("Convert coordinates to native voxels first");
    }
    for (const axis of "xyz") {
        const {w,h,data}=readTiff(bytes(base+"/"+axis+".tif"),inflate);
        if (!(data instanceof Float32Array) || (g.w && (w!==g.w || h!==g.h))) {
            throw Error("TIFXYZ requires matching float32 coordinates");
        }
        g.w=w; g.h=h; g[axis]=data;
    }
    return g;
}

function read306(root, blind, bytes, json, inflate) {
    const source=readGrid(root+"/segments/w040.tifxyz",bytes,json,inflate);
    const original=readGrid(root+"/segments/rebuild_Wa_p002.tifxyz",bytes,json,inflate);
    const target=materialize(original,original.scale);
    const input={x:3776,y:1792,w:2880,h:1920};
    const output={x:0,y:0,w:target.w-1,h:target.h-1};
    const suffix=blind ? "_blind.tif" : ".tif";
    function select(name,w,h) {
        const p=readTiff(bytes(root+"/predictions/"+name+suffix),inflate);
        if (p.w!==w || p.h!==h || !(p.data instanceof Uint8Array)) throw Error("Unexpected map " + name);
        return p.data;
    }
    const originalMap=name=>select("w040-letters/readerv3_"+name,input.w,input.h);
    const planes=[-4,-3,-2,-1,0,1,2].map(n=>originalMap("d"+(n>=0?"+":"")+n));
    const pair=originalMap("depthpair");
    const targetZero=select("rebuild-Wa_p002/readerv3_d+0",2624,1536);
    return evaluate(source,target,input,output,[4674,4664],planes,pair,targetZero,2624);
}

function makePreview(spec, bytes, json, inflate) {
    const source=readGrid(spec.source,bytes,json,inflate);
    let target=readGrid(spec.target,bytes,json,inflate);
    if (!spec.volume || typeof spec.volume!=="string" ||
        [source,target].some(g=>g.volume!=null && g.volume!==spec.volume)) {
        throw Error("Identify a single shared scan with volume");
    }
    if (spec.resample) {
        if (spec.resample!=="pitch") throw Error("Only explicit pitch resampling is supported");
        target=materialize(target,target.scale);
    }
    const maps=spec.maps.map(f=>readTiff(bytes(f),inflate));
    const input=spec.input, output=spec.output;
    if (!maps.length || ![input,output].every(p=>p && Number.isInteger(p.x) &&
        Number.isInteger(p.y) && Number.isInteger(p.w) && Number.isInteger(p.h) &&
        p.w>0 && p.h>0 && p.w*p.h<=134217728)) throw Error("Specify both pixel frames");
    if (maps.some(p=>p.w!==input.w || p.h!==input.h || p.data.constructor!==maps[0].data.constructor)) {
        throw Error("Source map size or type mismatch");
    }
    const axis=spec.axis ?? null;
    if (axis!==null && (!Array.isArray(axis) || axis.length!==2 || !axis.every(Number.isFinite))) {
        throw Error("Expected an XY axis or null");
    }
    if (maps.some(p=>p.data instanceof Float32Array && !p.data.every(Number.isFinite))) {
        throw Error("Nonfinite map values are not supported");
    }
    const planes=maps.map(p=>p.data);
    if (planes.length===1 && (spec.first ?? 0)!==0) throw Error("Single-map mode assumes depth zero");
    const result=preview(source,target,input,output,axis,planes,spec.first ?? 0,spec.radius ?? 6);
    // Single-map mode transfers scores at the corresponding UV regardless of
    // normal displacement. The offset is available for independent filtering.
    if (planes.length===1) {
        for (let k=0;k<result.mask.length;k++) if (result.mask[k]) result.mask[k]=255;
    }
    return result;
}

const inflate = (src,n) => inflateSync(src,{maxOutputLength:n});
const [action,path,option] = process.argv.slice(2);
if (action==="check" && path && (!option || option==="--blind")) {
    const root=resolve(path);
    const bytes=f=>readFileSync(f);
    const json=f=>JSON.parse(readFileSync(f,"utf8"));
    const result=read306(root,option==="--blind",bytes,json,inflate);
    console.log(JSON.stringify(result,null,2));
} else if (action==="preview" && path && option) {
    const conf=resolve(path), folder=dirname(conf);
    const bytes=f=>readFileSync(resolve(folder,f));
    const json=f=>JSON.parse(bytes(f).toString("utf8"));
    const spec=json(conf);
    const result=makePreview(spec,bytes,json,inflate);
    const {w,h}=spec.output;
    const dest=resolve(option);
    mkdirSync(dest);
    for (const key of ["scores","offset","mask"]) {
        writeFileSync(resolve(dest,key+".tif"),writeTiff(w,h,result[key]),{flag:"wx"});
    }
    const report={input:spec,census:result.census};
    writeFileSync(resolve(dest,"preview.json"),JSON.stringify(report,null,2)+"\n",{flag:"wx"});
    console.log(JSON.stringify(report.census));
} else {
    throw Error("Expected: check REPOSITORY [--blind]  or  preview SPEC.json NEW_FOLDER");
}
