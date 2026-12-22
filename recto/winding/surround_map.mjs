// SPDX-License-Identifier: MIT
import {readFileSync, writeFileSync} from "node:fs";
import {inflateSync} from "node:zlib";
import {readTiff,writeTiff} from "./shift_tiff.mjs";
import {rankDepth} from "./ink_surround.mjs";

const args=process.argv.slice(2);
if (args.length!==4) throw Error("Pass minus.tif single.tif plus.tif and a new output prefix");
const rows=args.slice(0,3).map(path=>readTiff(
    readFileSync(path), (buf,n)=>inflateSync(buf,{maxOutputLength:n})
));
const {w,h}=rows[0];
if (rows.some(a=>a.w!==w || a.h!==h)) throw Error("The grids must agree");
const {score,review}=rankDepth(rows.map(a=>a.data),w,h);
const scale=Float32Array.from(score,s=>s/1275);
writeFileSync(args[3]+"-rank.tif",writeTiff(w,h,scale),{flag:"wx"});
writeFileSync(args[3]+"-review.tif",writeTiff(w,h,review),{flag:"wx"});
