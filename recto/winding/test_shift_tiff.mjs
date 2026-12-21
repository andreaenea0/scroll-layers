import {readTiff, writeTiff} from "./shift_tiff.mjs";

for (const values of [new Uint8Array([0,5,255,1]),new Float32Array([NaN,-1.5,20,255.5])]) {
    const encoded=writeTiff(2,2,values);
    const {w,h,data}=readTiff(encoded);
    if (w!==2 || h!==2 || data.constructor!==values.constructor ||
        !data.every((v,i)=>Object.is(v,values[i]))) throw Error("TIFF round trip");
    let failed=false;
    try { readTiff(encoded.slice(0,-1)); } catch { failed=true; }
    if (!failed) throw Error("Accepted truncated TIFF");
}
console.log("TIFF checks passed");
