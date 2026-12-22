// SPDX-License-Identifier: MIT
import {readFileSync} from "node:fs";
import {join} from "node:path";
import {inflateSync} from "node:zlib";
import {readTiff} from "./shift_tiff.mjs";
import {rankDepth} from "./ink_surround.mjs";

const test=[
    "0500p2_3584_1408",
    "0500p2_3072_2176",
    "0500p2_3200_1536",
    "0500p2_2560_1152",
    "841_1920_3712",
    "841_2048_2944",
    "841_1664_2816",
    "841_1408_3200",
    "0009b_5504_2816",
    "0009b_5120_3072"
];
const development=[
    "0009b_5376_2304",
    "0009b_5504_3200",
    "0500p2_2176_1152",
    "0500p2_2944_1024",
    "0500p2_3712_896",
    "841_1792_3328",
    "841_2560_3328"
];

// Only the upstream 384² non-interlaced uint8 masks.
function reference(a, inflate) {
    const view=new DataView(a.buffer,a.byteOffset,a.byteLength);
    const w=view.getUint32(16),h=view.getUint32(20);
    if (view.getUint32(0)!==0x89504e47 || w!==384 || h!==384 ||
        a[24]!==8 || a[25]!==0 || a[28]) throw Error("Unexpected reference PNG");
    let n=0;
    const b=new Uint8Array(a.length);
    for (let t=8; t+12<=a.length;) {
        const k=view.getUint32(t);
        if (k>a.length-t-12) throw Error("Short PNG chunk");
        if (view.getUint32(t+4)===0x49444154) {
            b.set(a.subarray(t+8,t+8+k),n);
            n+=k;
        }
        t+=k+12;
    }
    const raw=inflate(b.subarray(0,n),h*(w+1));
    if (raw.length!==h*(w+1)) throw Error("Short reference mask");
    const out=new Uint8Array(w*h);
    for (let y=0;y<h;y++) {
        let j=y*(w+1);
        const f=raw[j++];
        if (f>4) throw Error("Unexpected PNG filter");
        for (let x=0;x<w;x++) {
            const k=y*w+x,left=x?out[k-1]:0,up=y?out[k-w]:0,diag=y&&x?out[k-w-1]:0;
            const p=left+up-diag,A=Math.abs(p-left),B=Math.abs(p-up),C=Math.abs(p-diag);
            const paeth=A<=B&&A<=C?left:B<=C?up:diag;
            const pred=[0,left,up,(left+up)>>1,paeth];
            out[k]=raw[j++]+pred[f];
        }
    }
    return out;
}

function readRow(read, inflate, name) {
    const ref=reference(read(`inputs/${name}/reference.png`),inflate);
    function tif(path) {
        const {w,h,data}=readTiff(read(path),inflate);
        if (w!==384 || h!==384 || !(data instanceof Uint8Array))
            throw Error("Unexpected prediction map");
        return data;
    }
    const row={name,w:384,h:384,ref,mirror:tif(`mirror42/${name}/single-reverse.tif`)};
    for (const k of [42,43]) {
        const load=stem=>tif(`seed${k}/${name}/centered/${stem}-reverse.tif`);
        row[k]=["minus","single","plus"].map(load);
        const max=load("max");
        const [a,b,c]=row[k];
        if (!max.every((v,j)=>v===Math.max(a[j],b[j],c[j])))
            throw Error("Window maximum mismatch");
    }
    return row;
}

function histogram() {
    return {positive:new Uint32Array(1276),negative:new Uint32Array(1276)};
}
function count(tally, score, label) {
    if (label===255) ++tally.positive[score];
    else if (label===0) ++tally.negative[score];
    else if (label!==128) throw Error("Unexpected reference label");
}
function ap(tally) {
    let n=0,tp=0,s=0;
    for (let j=1275;j>=0;--j) {
        const a=tally.positive[j],b=tally.negative[j];
        if (!a&&!b) continue;
        n+=a+b;
        tp+=a;
        s+=a*tp/n;
    }
    return tp ? s/tp : null;
}
function metrics(tp,fp,ink) {
    return {tp,fp,precision:tp+fp?tp/(tp+fp):null,recall:ink?tp/ink:null,
            dice:ink+tp+fp?2*tp/(ink+tp+fp):null};
}
function evaluate(rows) {
    const pooled={},results=[];
    for (const k of [42,43]) {
        const base=histogram(),updated=histogram(),mirror=histogram();
        const sums=[0,0,0,0,0,0];
        let n=0,ink=0,empty=0,b0=0,b1=0,b2=0;
        for (const row of rows) {
            const {name,w,h,ref}=row;
            const {peak,score,review}=rankDepth(row[k],w,h);
            const before=histogram(),after=histogram(),mir=histogram();
            let e=0,m=0;
            const counts=[0,0,0,0,0,0];
            for (let j=0;j<w*h;j++) {
                const y=ref[j];
                if (y===128) continue;
                m++;
                e+=+(y===255);
                count(before,peak[j],y);
                count(after,score[j],y);
                count(mir,row.mirror[j],y);
                count(base,peak[j],y);
                count(updated,score[j],y);
                count(mirror,row.mirror[j],y);
                const offset=y===255?0:1;
                if (peak[j]>=128) counts[offset]++;
                if (peak[j]>=130) counts[2+offset]++;
                if (review[j]===255) counts[4+offset]++;
            }
            n+=m;
            ink+=e;
            if (!e) {
                empty++;
                b0+=counts[1];
                b1+=counts[3];
                b2+=counts[5];
            }
            counts.forEach((v,i)=>{sums[i]+=v});
            results.push({name,seed:k,cells:m,ink:e,ap_max:ap(before),ap_rank:ap(after),
                ap_mirror42:ap(mir),max:metrics(counts[0],counts[1],e),
                scalar:metrics(counts[2],counts[3],e),keep:metrics(counts[4],counts[5],e)});
        }
        pooled[k]={cells:n,ink,ap_max:ap(base),ap_rank:ap(updated),ap_mirror42:ap(mirror),
            max:metrics(sums[0],sums[1],ink),scalar:metrics(sums[2],sums[3],ink),
            keep:metrics(sums[4],sums[5],ink),retention:sums[0]?sums[4]/sums[0]:null,
            zero_regions:empty,zero_fp:{max:b0,scalar:b1,keep:b2}};
    }
    return {pooled,results};
}

const root=process.argv[2], list=process.argv[3]==="--development" ? development : test;
if (!root) throw Error("Pass the unzipped evidence folder or the earlier examples with --development");
const read=path=>readFileSync(join(root,path));
const inflate=(buf,n)=>inflateSync(buf,{maxOutputLength:n});
const rows=list.map(name=>readRow(read,inflate,name));
console.log(JSON.stringify(evaluate(rows),null,2));
