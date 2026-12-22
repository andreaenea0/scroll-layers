// SPDX-License-Identifier: MIT
// Offline integration test for point-patch.html. No network, browser or packages.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
const html=readFileSync(new URL("./point-patch.html",import.meta.url),"utf8");
const [math,run,app]=[...html.matchAll(/<script[^>]*>([\s\S]*?)<\/script>/g)].map(m=>m[1]);
const element=()=>({
    value:"",get valueAsNumber(){return Number(this.value);},append(){},addEventListener(){},
    replaceChildren(){},scrollIntoView(){},focus(){},classList:{toggle(){}}
});
const ids=new Map([...html.matchAll(/\bid="([^"]+)"/g)].map(m=>[m[1],element()]));
const el=id=>{assert.ok(ids.has(id),id);return ids.get(id);};
const document={getElementById:el,createElement:element};
el("math").textContent=math;
el("run").textContent=run;
const requests=[];
const header={zarr_format:2,dtype:"|u1",shape:[20000,13000,13000],chunks:[128,128,128],
    dimension_separator:"/",order:"C",fill_value:0,filters:null,compressor:null};
const bucket="https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/";
const pixel=(z,y,x)=>50+(((y*37+3*x+z*2)%227)>>1);
let serve=url=>{
    if(url.endsWith("/.zarray"))return new Response(JSON.stringify(header));
    const [z0,y0,x0]=url.split("/").slice(-3).map(n=>Number(n)*128);
    const data=new Uint8Array(128**3);
    let at=0;
    for(let z=0;z<128;z++)for(let y=0;y<128;y++)for(let x=0;x<128;x++){
        data[at++]=pixel(z0+z,y0+y,x0+x);
    }
    return new Response(data);
};
const fetch=async(url,o)=>{
    requests.push(url);
    assert.ok(url.startsWith(bucket));
    assert.deepEqual([o.mode,o.credentials,o.redirect,o.referrerPolicy],["cors","omit","error","no-referrer"]);
    return serve(url,o);
};
class Worker {
    terminate(){}
    postMessage(data){
        const self={postMessage:msg=>this.onmessage({data:msg})};
        new Function("self","fetch",math+"\n"+run)(self,fetch);
        self.onmessage({data});
    }
}
const {state,nativeSpec,nativeLayout,nativeFromForm,install,exportGrid,zipMembers,nativeBytes}=new Function(
    "fetch","document","Worker","DOMParser",math+"\n"+app+
    "\ndraw=frame; return {state,nativeSpec,nativeLayout,nativeFromForm,install,exportGrid,zipMembers,nativeBytes};"
)(fetch,document,Worker,class {
    parseFromString(xml) {
        const get=k=>xml.split("<"+k+">")[1]?.split("</"+k+">")[0];
        return {documentElement:{nodeName:"Error",querySelector:k=>({textContent:get(k)})}};
    }
});
assert.equal(requests.length,0);
el("nativeStart").onclick();
el("native1447").onclick();
assert.deepEqual(nativeFromForm().origin,[12084,4107,4107]);
assert.equal(nativeFromForm().id,"20250521151220");
el("native841").onclick();
const s=nativeFromForm();
assert.equal(s.id,"20250821151531");
assert.equal(s.pitch,9.366);
assert.deepEqual(s.origin,[14221,4095,3535]);
assert.equal(s.keys.length,8);
assert.equal(el("nativeFetch").disabled,false);
const path=s.url.slice(bucket.length);
const s3="s3://vesuvius-challenge-open-data/"+path;
const xyz="64,64,64";
assert.deepEqual(nativeSpec(s3,xyz).keys,[[0,0,0]]);
assert.deepEqual(nativeSpec(s3+"/0#vc-base-scale=1","63.5, 64, 64").xyz,[127,128,128]);
assert.deepEqual(nativeSpec(s3,xyz,"2").xyz,[256,256,256]);
assert.throws(()=>nativeSpec(s3+"#vc-base-scale=1",xyz,"2"));
for(const url of [s.url+"?secret=1",s.url+"/..",s.url+"#vc-base-scale=13",s.url+"/1",
    s.url.replace("https://","https://user@"),s.url.replace(".com/",".com.example/"),"file:///tmp/no"]){
    assert.throws(()=>nativeSpec(url,xyz),url);
}
for(const coords of ["64,-64,64","64,64","64,,64","00,64,64","64.5,64,64","Infinity,64,64"]){
    assert.throws(()=>nativeSpec(s3,coords),coords);
}
for(const delta of [{shape:[13000,13000,13000]},{dtype:"<u2"},{compressor:{id:"zstd"}},{order:"F"},
    {chunks:[128,128,64]},{fill_value:1},{dimension_separator:"."},{zarr_format:3},{filters:[{}]}]){
    assert.throws(()=>nativeLayout(new TextEncoder().encode(JSON.stringify({...header,...delta})),s.origin));
}
assert.equal(requests.length,0,"Planning must not touch the network");
await el("nativeFetch").onclick();
assert.ok(state.grids.joint && state.grids.fit,el("status").textContent);
assert.equal(el("save").disabled,false);
assert.equal(el("volume").value,s.id);
assert.ok(el("originX").readOnly && el("volume").readOnly);
assert.deepEqual(state.mark,[64,64,64]);
assert.deepEqual(requests,[s.url+"/0/.zarray",...s.keys.map(key=>s.url+"/0/"+key.join("/"))]);
for(let i=0;i<state.data.ct.length;i++){
    const [z,y,x]=s.origin;
    assert.equal(state.data.ct[i],pixel(z+(i>>14),y+((i>>7)&127),x+(i&127)));
}
const makeZip=id=>exportGrid(state.grids.fit,state.mark,s.origin,id,"12345678",state.data.credit,
    state.marks,state.weights,state.fitMode,state.data.native);
assert.throws(()=>makeZip("wrong"));
const zip=zipMembers(makeZip(s.id));
const bytes=name=>zip.get("point-12345678.tifxyz/"+name).bytes;
const json=name=>JSON.parse(new TextDecoder().decode(bytes(name)));
assert.deepEqual(json("meta.json").coordinates,{volume_uuid:s.id,scale_factor:1});
assert.deepEqual(json("trace.json").source.focus_xyz_l0,s.xyz);
assert.deepEqual(json("trace.json").seed_xyz,s.xyz);
assert.deepEqual(json("trace.json").origin_zyx,s.origin);
for(const [i,axis] of [..."xyz"].entries()){
    const tif=bytes(axis+".tif");
    const v=new DataView(tif.buffer,tif.byteOffset,tif.byteLength);
    assert.equal(v.getFloat32(160+4*(16*32+16),true),s.xyz[i]);
}
assert.deepEqual(json("trace.json").ct_blocks,{status:"all-present",
    blocks:s.keys.map(key_zyx=>({key_zyx,present:true,constant:false}))});
const loaded=state.data;
const first=s.url+"/0/"+s.keys[0].join("/");
const absent=(key)=>new Response("<Error><Code>NoSuchKey</Code><Key>"+key+"</Key></Error>",{status:404});
const constant=value=>new Response(new Uint8Array(128**3).fill(value));
serve=url=>url.endsWith("/.zarray")?new Response(JSON.stringify(header)):
    url===first?absent(url.slice(bucket.length)):constant(143);
await el("nativeFetch").onclick();
assert.match(el("nativePlan").textContent,/1 of 8 CT blocks are absent/);
assert.ok(el("nativePlan").textContent.includes(s.keys[0].join("/")));
assert.equal(state.data,loaded);
serve=url=>url.endsWith("/.zarray")?new Response(JSON.stringify(header)):constant(url===first?0:143);
await el("nativeFetch").onclick();
assert.match(el("nativePlan").textContent,/Each CT block is constant/);
assert.equal(state.data,loaded);
serve=()=>absent("wrong/key");
await assert.rejects(nativeBytes(first,true,new AbortController().signal),/unavailable/);
serve=()=>new Response("",{status:403});
await el("nativeFetch").onclick();
assert.match(el("nativePlan").textContent,/403/);
assert.equal(state.data,loaded);
serve=(_url,{signal})=>new Promise((resolve,reject)=>signal.addEventListener("abort",()=>reject(signal.reason)));
const pending=el("nativeFetch").onclick();
assert.equal(el("nativeCancel").hidden,false);
el("nativeCancel").onclick();
await pending;
assert.match(el("nativePlan").textContent,/cancelled/);
assert.equal(el("nativeCancel").hidden,true);
assert.equal(state.data,loaded);
for(const size of [33,128**3+1]){
    serve=()=>new Response(new Uint8Array(size));
    await assert.rejects(nativeBytes(s.url+"/0/0/0/0",true,new AbortController().signal),/Incomplete|large/);
}
install({ct:state.data.ct,origin:[0,0,0],point:null},"Local file");
assert.equal(el("volume").readOnly,false);
assert.equal(el("originY").readOnly,false);
assert.match(el("caseName").textContent,/unknown/);
console.log("Pass: missing and constant block seams, no startup fetch, both presets, scale and URL checks, 8 synthetic blocks, all 128³ voxels, trace, TIFXYZ, HTTP failure, cancellation, local reset.");
