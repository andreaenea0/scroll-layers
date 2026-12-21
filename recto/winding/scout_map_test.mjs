// SPDX-License-Identifier: MIT
import { readFileSync } from "node:fs";
import { inflateRawSync } from "node:zlib";
import { createHash } from "node:crypto";
import { load343,plan,queue,rankings,compare,selfTest,sources,SIDE } from "./scout_map.mjs";

const [archive,labels,method="bends"]=process.argv.slice(2);
if(archive==="--test")console.log(selfTest());
else if(archive){
    const raw=readFileSync(archive);
    const id=createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
    if(id!=="a82442d5adada63e92401986539f9fa2af73e49a")throw Error("Get the original 343.zip");
    const {map,mask,w,h}=load343(raw,(slice,n)=>inflateRawSync(slice,{maxOutputLength:n}));
    const p=plan(map,mask,w,h);
    if(!labels || labels==="--queue"){
        const rows=queue(p,method).slice(0,p.sizes[2]);
        console.log("y,x,side");
        for(const [y,x] of rows)console.log([y,x,SIDE].join(","));
    }else{
        const orders=rankings(p);
        const bytes=readFileSync(labels);
        if(createHash("sha256").update(bytes).digest("hex")!==
            "d431a5db05dccc811d2fbf5205c1c068c9121a46d7a676ef1967f4c192d3aad1")throw Error("Check the original box file");
        const doc=JSON.parse(bytes.toString("utf8"));
        if(doc.frame!=="raw")throw Error("Check frame");
        const result=compare(p,orders,doc.letters.map(v=>v.box));
        console.log(JSON.stringify(result,null,2));
    }
}else {
    console.log("Run with 343.zip [boxes.json] or 343.zip --queue [bends|scout|intensity|dense].");
    console.log(sources);
}
