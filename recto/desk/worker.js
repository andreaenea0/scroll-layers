// Runs in a dedicated worker. No trace bytes or filenames go into a request.
"use strict"

const {revise} = require("./changes.cjs")
const {makeGrid} = require("./grid.cjs")
const {archive} = require("./zip.cjs")
const {read,write} = require("./adapters.cjs")
const {checkLayout} = require("./layout.cjs")
const files = require("node:fs/promises")
const {scans,fixture} = require("./inputs.json")
const baseURL = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
const post = (type,data) => self.postMessage({type,...data})
const positive = p => p.every(x => Number.isFinite(x) && x>0)

async function digest(a) {
  const b = await crypto.subtle.digest("SHA-256",a)
  return Array.from(new Uint8Array(b),v=>v.toString(16).padStart(2,"0")).join("")
}

async function example() {
  const a=new Float32Array(144*144*3).fill(-1), b=a.slice()
  const rows=fixture.csv.trim().split("\n")
  if (rows.length!==3200) throw new Error("Missing example data")
  rows.forEach((s,i)=>{
    const pts=s.split(",").map(Number), col=12+i%80, row=52+Math.floor(i/80)
    if (pts.length!==3 || !positive(pts)) throw new Error("Invalid example data")
    const j=3*(144*row+col)
    b.set(pts,j)
    if (col<52) a.set(pts,j)
  })
  const mesh={w:144,h:144,names:[],meta:{scale:[9.362/47.46,9.362/47.46]}}
  for (const [i,p] of [a,b].entries()) {
    if (await digest(p)!==fixture.hashes[i]) throw new Error("Example input checksum failed")
    await write(i===0?"before":"after",mesh,p)
  }
}

async function request(path,size) {
  // URLs use the fixed volume catalog and integer tile indices only.
  for (let i=0;i<3;i++) {
    try {
      const r=await fetch(baseURL+path,{mode:"cors",cache:"default",credentials:"omit",
        referrerPolicy:"no-referrer",redirect:"error",signal:AbortSignal.timeout(45000)})
      // A sparse Zarr v2 key has the declared fill value of zero. Match
      // the CLI by requiring the S3 error to identify the exact key.
      if (r.status===404 && size===128**3) {
        const reason=await r.text()
        if (reason.includes("<Code>NoSuchKey</Code>") && reason.includes("<Key>"+path+"</Key>")) {
          return new Uint8Array(size)
        }
      }
      if (!r.ok) throw new Error("Public CT returned HTTP "+r.status+" for "+path)
      if (Number(r.headers.get("content-length"))>size) throw new Error("Oversized CT response")
      const data=new Uint8Array(await r.arrayBuffer())
      if (data.length>size) throw new Error("Oversized CT input")
      return data
    } catch (e) {
      if (i===2) throw e
      await new Promise(resolve=>setTimeout(resolve,750*(i+1)))
    }
  }
}

async function volume(info) {
  const meta=JSON.parse(new TextDecoder().decode(await request(info.volume+".zarray",65536)))
  checkLayout(meta)
  const tiles=new Map()
  let reads=0, stage="Sampling CT"
  async function block([x,y,z]) {
    const key=[z,y,x].join("/")
    if (tiles.has(key)) {
      const data=tiles.get(key)
      tiles.delete(key)
      tiles.set(key,data)
      return data
    }
    const a=await request(info.volume+key,128**3)
    if (a.length!==128**3) throw new Error("Incomplete CT block "+key)
    if (tiles.size>=64) tiles.delete(tiles.keys().next().value)
    tiles.set(key,a)
    reads++
    post("progress",{stage,reads})
    return a
  }
  const grid=makeGrid(meta.shape,info.step,block)
  const high=makeGrid(meta.shape,[1,1,1],block)
  grid.native=()=>{
    stage="Calibrating depth"
    post("progress",{stage,reads})
    return high
  }
  return {grid,high,reads:()=>reads}
}

function reviewSites(after,out) {
  const sites=[]
  for (let k=out.shifts.length-1;k>=0 && sites.length<8;k--) {
    const {j,distance}=out.shifts[k]
    const row=Math.floor(j/after.w),column=j%after.w
    if (sites.some(v=>Math.max(Math.abs(v.row-row),Math.abs(v.column-column))<Math.ceil(12/after.factor))) continue
    const xyz=Array.from(out.result.slice(3*j,3*j+3))
    sites.push({row,column,distance,xyz,focus:xyz.map(Math.round).join(", ")})
  }
  return sites
}

async function correct(task) {
  const {id,direction,method,exampleRun}=task
  const info=scans[id]
  if (!Object.hasOwn(scans,id) || !["right","left","up","down"].includes(direction) ||
      !["carry","calibrate"].includes(method)) throw new Error("Choose a scan, edge and method")
  if (exampleRun) {
    if (id!=="139" || direction!=="right" || method!=="calibrate") throw new Error("Wrong demo settings")
    await example()
  } else {
    await files.attach("before",task.before)
    await files.attach("after",task.after)
  }
  const before=await read("before",info), after=await read("after",info)
  if (before.factor!==after.factor || before.meta.scale.some((s,i)=>Math.abs(s-after.meta.scale[i])>1e-6)) {
    throw new Error("Grid pitch changed between snapshots")
  }
  for (const n of before.names) if (!after.names.includes(n)) throw new Error("Missing proposal channel "+n)
  const ct=await volume(info)
  const out=await revise(before,after,direction,after.factor,ct.grid,method==="carry"?"carry":true)
  if (ct.grid.stats().outside || ct.high.stats().outside) throw new Error("Region outside public CT")
  const n=out.shifts.length
  if (!n) throw new Error("No eligible extension. Check the chosen edge, visibility and support.")
  const sha256=await digest(out.result)
  let verification
  if (exampleRun) {
    const {fingerprint}=require("./check.cjs")
    const check=require("./check.json")
    if (await digest(fingerprint(out.result,check.hex))!==check.sha256) {
      throw new Error("The demo coordinates differ from the published result")
    }
    verification=sha256===fixture.hashes[2] ? "exact" : "within 0.003 voxel per component"
  }
  const sites=reviewSites(after,out)
  const report={source:info.name,volume:info.volume,direction,mode:method,
    dimensions:[after.w,after.h],offset:out.offset,subdivisions:after.factor,
    approved:out.approved,added:out.added,adjusted:n,skipped:out.skipped,
    shiftVoxels:{median:out.shifts[Math.floor(n/2)].distance,
      p95:out.shifts[Math.floor(.95*n)].distance,max:sites[0].distance},
    largest:sites[0],sites,sha256,verification,blocksForFit:ct.reads()}
  await write("review.tifxyz",after,out.result)
  await files.writeFile("result.json",JSON.stringify(report,null,2)+"\n")
  const zip=new Blob(archive(await files.outputs()),{type:"application/zip"})
  post("ready",{report,zip})
  return {after,points:out.result,sites,ct}
}

// Intersect the actual native grid triangles with a CT plane. Never draw
// across an empty or masked cell. The section uses native, unfiltered CT.
function sectionLines(mesh,points,axes,level,x0,y0,width,height) {
  const {w,h,state}=mesh
  const [a,b,c]=axes, out=[]
  const coord=(j,k)=>points[3*j+k]
  function triangle(i,j,k) {
    if (state[i]!==1 || state[j]!==1 || state[k]!==1) return
    const s=[]
    function cut(p,q) {
      const z=coord(p,c), t=coord(q,c)
      if ((z<level)===(t<level)) return
      const u=(level-z)/(t-z)
      s.push((1-u)*coord(p,a)+u*coord(q,a)-x0,(1-u)*coord(p,b)+u*coord(q,b)-y0)
    }
    cut(i,j);cut(j,k);cut(k,i)
    if (s.length===4 && Math.max(s[0],s[2])>=0 && Math.max(s[1],s[3])>=0 &&
        Math.min(s[0],s[2])<width && Math.min(s[1],s[3])<height) out.push(...s)
  }
  for (let r=0;r<h-1;r++) {
    for (let u=0;u<w-1;u++) {
      const j=r*w+u
      if (state[j]!==1 || state[j+w+1]!==1) continue
      triangle(j,j+1,j+w+1)
      triangle(j,j+w+1,j+w)
    }
  }
  return new Float32Array(out)
}

async function section(ctx,{index,plane,offsets,ticket}) {
  const site=ctx.sites[index]
  const axes={XY:[0,1,2],XZ:[0,2,1],YZ:[1,2,0]}[plane]
  if (!site || !Array.isArray(axes) || !Array.isArray(offsets) || offsets.length!==3 ||
      !offsets.every(x=>Number.isInteger(x) && Math.abs(x)<=24)) throw new Error("Invalid section")
  const [a,b,c]=axes
  const width=240,height=144
  const center=site.xyz.map((x,i)=>Math.round(x)+offsets[i]),level=center[c]
  const x0=center[a]-width/2,y0=center[b]-height/2
  const p=[0,0,0], probes=[]
  p[c]=level
  for (let y=y0;y<=y0+height;y+=48) {
    for (let x=x0;x<=x0+width;x+=48) {
      p[a]=x; p[b]=y
      probes.push(p.slice())
    }
  }
  const native=ctx.ct.high, outside=native.stats().outside
  await native.prepare(probes,26)
  const raw=new Uint8ClampedArray(width*height)
  for (let y=0;y<height;y++) {
    p[b]=y0+y
    for (let x=0;x<width;x++) {
      p[a]=x0+x
      raw[y*width+x]=native.sample(...p)
    }
  }
  // An inspection slice can run off the edge of a scan. Show this explicitly.
  const lines=points=>sectionLines(ctx.after,points,axes,level,x0,y0,width,height)
  return {ticket,center,level,plane,width,height,raw,before:lines(ctx.after.points),after:lines(ctx.points),
    x0,y0,edge:native.stats().outside>outside}
}

let context,latest,drawing=false
async function draw() {
  if (drawing) return
  drawing=true
  try {
    while (latest) {
      const task=latest
      latest=null
      try {
        post("section",await section(context,task))
      } catch (e) {
        post("sectionError",{ticket:task.ticket,message:e.message})
      }
    }
  } finally { drawing=false }
}
self.onmessage=async e=>{
  if (e.data.type==="fit") {
    try {
      context=await correct(e.data)
    } catch (err) {
      post("error",{message:err.message})
    }
  } else if (e.data.type==="section" && context) {
    latest=e.data
    await draw()
  }
}
