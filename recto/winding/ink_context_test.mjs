// SPDX-License-Identifier: MIT
import { readFileSync, writeFileSync } from "node:fs";
import { join } from "node:path";
import { inflateRawSync } from "node:zlib";
import { createHash } from "node:crypto";
import { region, readArray, experiment, check } from "./ink_context.mjs";
import { writeTiff } from "./shift_tiff.mjs";

const ids={
    "w058": {
        "guided": "12bb576ceb383b9f06b3376bb60cb21169e175e1",
        "harmonic": "9ce977fad6199ddb73a0e7df474be3f608edc9e0",
        "labels": "4408011d15be0fa0a27e2e0d1c4dbd399cf527a4",
        "published": "744a8db149186a541a694873c7bf82df1b0bcf93",
        "villa": "669fa04761dda93cdebfb1fa5d15c8c40212a6f1"
    },
    "w060": {
        "guided": "ef07528f6c1afa49cf2d043cd8556e4f9a541832",
        "harmonic": "e8005d73d1aface0821bc00f1ef2f7f7b95e8452",
        "labels": "40c103a94db44faf150136a2608de3826ea31548",
        "published": "86d4d6a411140a5d10e07f3e3ee2b8c3ce7e2f97",
        "villa": "066ce85c703a6d697baa17dab60e051019f92711"
    }
};
const [folder,which,target]=process.argv.slice(2);
const inflate=(a,n)=>inflateRawSync(a,{maxOutputLength:n});
if(folder==="--test"){
    console.log(check());
}else if(folder==="--map"&&which&&target){
    const inputs=readArray(readFileSync(which),"logits",inflate,"<f4");
    writeFileSync(target,writeTiff(1536,1152,region(inputs)),{flag:"wx"});
}else if(folder&&Object.hasOwn(ids,which)) {
    function get(name){
        const bytes=readFileSync(join(folder,which,name+".npz"));
        const id=createHash("sha1").update("blob "+bytes.length+"\0").update(bytes).digest("hex");
        if(id!==ids[which][name])throw Error("Check original "+name+" archive");
        return bytes;
    }
    const result=experiment(get,inflate);
    console.log(JSON.stringify(result,null,2));
}else{
    throw Error("Use --test, --map guided.npz context.tif, or the examples folder and w058 or w060.");
}
