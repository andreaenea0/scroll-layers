// Input adapter for the two pinned RectoLocalScrollSolvers cases.
// No scorer, ground truth, model, or neighboring mesh is read here.
// Run from a checkout with Node 20 or later. No npm dependencies.
"use strict"

const fs = require("node:fs/promises")
const path = require("node:path")
const {createHash, randomUUID} = require("node:crypto")
const {sampler, grow} = require("./solver.cjs")
const {revision, cases} = require("./cases.json")

const github = "https://raw.githubusercontent.com/nestorvfx/RectoLocalScrollSolvers/"
const s3 = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
const digest = data => createHash("sha256").update(data).digest("hex")

async function download(url, limit, missingKey = undefined) {
  for (let attempt = 0; ; attempt++) {
    try {
      const r = await fetch(url, {redirect:"error", signal:AbortSignal.timeout(45000)})
      if (r.status === 404 && missingKey) {
        const error = await r.text()
        if (error.includes("<Code>NoSuchKey</Code>") &&
            error.includes("<Key>"+missingKey+"</Key>")) return new Uint8Array(limit)
      }
      if (!r.ok) throw new Error("HTTP "+r.status+" for "+url)
      if (Number(r.headers.get("content-length")) > limit) throw new Error("Oversized input")
      const data = new Uint8Array(await r.arrayBuffer())
      if (data.length > limit) throw new Error("Oversized input")
      return data
    } catch (e) {
      if (attempt === 3) throw e
      await new Promise(resolve => setTimeout(resolve,1000*(2**attempt)))
    }
  }
}

function tiles({shape, origin, step}) {
  const ranges = shape.map((length,i) => {
    const a = Math.floor(origin[i]/128)
    const b = Math.floor((origin[i]+(length-1)*step[i])/128)
    return Array.from({length:b-a+1},(_,j) => a+j)
  })
  const out = []
  for (const z of ranges[2]) for (const y of ranges[1]) for (const x of ranges[0]) {
    out.push([x,y,z])
  }
  return out
}

function unpack(crop, block, tile, {shape, origin, step}) {
  if (block.length !== 128**3) throw new Error("Truncated CT chunk")
  const lo = tile.map((b,i) => Math.max(0,Math.ceil((128*b-origin[i])/step[i])))
  const hi = tile.map((b,i) => Math.min(shape[i],Math.ceil((128*(b+1)-origin[i])/step[i])))
  const [dx,dy,dz] = step, [,ny,nz] = shape
  for (let x = lo[0]; x < hi[0]; x++) {
    const u = (origin[0]+x*dx)%128
    for (let z = lo[2]; z < hi[2]; z++) {
      const w = (origin[2]+z*dz)%128
      const offset = (x*nz+z)*ny
      for (let y = lo[1]; y < hi[1]; y++) {
        const v = (origin[1]+y*dy)%128
        crop[offset+y] = block[(w*128+v)*128+u]
      }
    }
  }
}

function checkLayout(meta) {
  if (meta.zarr_format !== 2 || meta.dtype !== "|u1" || meta.order !== "C" ||
      String(meta.chunks) !== "128,128,128" || meta.dimension_separator !== "/" ||
      meta.compressor !== null || meta.filters !== null || meta.fill_value !== 0) {
    throw new Error("Unexpected native CT format")
  }
}

async function volume(info) {
  const header = await download(s3+info.volume+".zarray",65536)
  const meta = JSON.parse(new TextDecoder().decode(header))
  checkLayout(meta)
  const bytes = new Uint8Array(info.shape.reduce((a,b) => a*b))
  const queue = tiles(info)
  console.log("Reading",queue.length,"native CT chunks")
  async function worker() {
    while (queue.length) {
      const tile = queue.pop(), [x,y,z] = tile
      const key = info.volume+[z,y,x].join("/")
      unpack(bytes,await download(s3+key,128**3,key),tile,info)
    }
  }
  await Promise.all(Array.from({length:4}, worker))
  return bytes
}

// Only the three hash-verified TIFF channels of these cases use this
// layout. Reuse their one-strip headers when writing the new XYZ values.
// All coordinates stored in this format are little-endian float32.
function decode(info, channels) {
  const [width,height] = info.dimensions
  const p = new Float32Array(3*width*height)
  for (let a = 0; a < 3; a++) {
    const raw = channels[a]
    if (digest(raw) !== info.channels[a] || raw.length !== 272+width*height*4) {
      throw new Error("Changed public coordinate image")
    }
    const view = new DataView(raw.buffer,raw.byteOffset,raw.byteLength)
    for (let j = 0; j < width*height; j++) p[3*j+a] = view.getFloat32(272+j*4,true)
  }
  return p
}

function inputs(info, p) {
  const [w,h] = info.dimensions
  const horizontal = info.direction === "right" || info.direction === "left"
  const height = horizontal ? w : h, width = horizontal ? h : w
  // Rotate without reflecting the chart. The photometric term depends on
  // the sign of the normal, and swapping axes alone would reverse it.
  const index = {
    right: (x,y) => (h-1-x)*w+y,
    down: (x,y) => y*w+x,
    left: (x,y) => x*w+w-1-y,
    up: (x,y) => (h-1-y)*w+w-1-x
  }[info.direction]
  const lines = [], targets = []
  let common = 0, known = 0
  for (let x = 0; x < width; x++) {
    const line = []
    for (let y = 0; y < height; y++) {
      const j = 3*index(x,y)
      if (p[j] >= 0 && p[j+1] >= 0 && p[j+2] > 0) line.push(y)
    }
    if (!line.length) continue
    const start = line[0], end = line.at(-1)
    if (end-start+1 !== line.length || end+info.count >= height) {
      throw new Error("Expected consecutive known vertices followed by unused space")
    }
    if (lines.length && lines.at(-1).x !== x-1) throw new Error("Gap across the measured band")
    known += line.length
    common = Math.max(start,common)
    lines.push({x,end})
    targets.push(Array.from({length:info.count},(_,i) => index(x,end+i+1)))
  }
  if ((info.known != null && known !== info.known) ||
      (info.cells != null && targets.length*info.count !== info.cells)) {
    throw new Error("Unexpected size of the known band or the target")
  }
  const columns = lines.map(({x,end}) => Array.from({length:end-common+1},(_,k) => {
    const j = 3*index(x,k+common)
    return [p[j],p[j+1],p[j+2]]
  }))
  return {columns, targets, known}
}

function reconstruct(info, channels, bytes) {
  if (digest(bytes) !== info.pixels) throw new Error("CT pixels differ from the published crop")
  const p = decode(info,channels)
  const {columns,targets} = inputs(info,p)
  const result = grow(sampler(bytes,info),columns,info.count)
  const out = {}
  for (const [label,lines] of Object.entries(result)) {
    const points = p.slice()
    for (let i = 0; i < targets.length; i++) {
      targets[i].forEach((j,k) => points.set(lines[i][k],3*j))
    }
    out[label] = points
  }
  return out
}

async function writeMesh(folder, info, channels, points) {
  const lower = [Infinity, Infinity, Infinity]
  const upper = [-Infinity, -Infinity, -Infinity]
  let valid = 0
  for (let j = 0; j < points.length; j += 3) {
    if (points[j] === -1 && points[j+1] === -1 && points[j+2] === -1) continue
    for (let a = 0; a < 3; a++) {
      const v = points[j+a]
      if (!Number.isFinite(v) || v < 0 || (a === 2 && v === 0)) throw new Error("Invalid output")
      lower[a] = Math.min(lower[a],v)
      upper[a] = Math.max(upper[a],v)
    }
    valid++
  }
  if (valid !== info.known+info.cells) throw new Error("Incomplete output")
  await fs.mkdir(folder)
  for (let a = 0; a < 3; a++) {
    const raw = new Uint8Array(channels[a])
    const view = new DataView(raw.buffer)
    for (let j = 0; j < points.length/3; j++) view.setFloat32(272+j*4,points[3*j+a],true)
    await fs.writeFile(path.join(folder,"xyz"[a]+".tif"),raw,{flag:"wx"})
  }
  const meta = {
    format:"tifxyz", type:"seg", uuid:randomUUID(),
    scale:[0.19726085124315212,0.19726085124315212], bbox:[lower,upper],
    voxel_size_um:9.362, volume:info.volume.split("/")[2].split("-")[0]
  }
  await fs.writeFile(path.join(folder,"meta.json"),JSON.stringify(meta,null,2)+"\n",{flag:"wx"})
}

async function main(args) {
  const [id,folder,flag] = args
  const info = cases[id]
  if (!Object.hasOwn(cases,id) || !folder || flag !== "--fetch" || args.length !== 3) {
    throw new Error("Usage: node recto/example.cjs 211|139 NEW_DIRECTORY --fetch")
  }
  if (new Uint8Array(new Uint16Array([1]).buffer)[0] !== 1) {
    throw new Error("Use a little-endian machine")
  }
  const dir = path.resolve(folder)
  await fs.mkdir(path.dirname(dir),{recursive:true})
  await fs.mkdir(dir)
  const base = github+revision+"/"+info.source+"sheet.tifxyz/"
  const channels = await Promise.all(["x","y","z"].map(a => download(base+a+".tif",200000)))
  decode(info,channels)
  const bytes = await volume(info)
  const start = performance.now()
  const results = reconstruct(info,channels,bytes)
  const seconds = (performance.now()-start)/1000
  const report = {source:info.name, measured:info.known, proposed:info.cells, seconds}
  for (const [label,points] of Object.entries(results)) {
    const hash = digest(new Uint8Array(points.buffer))
    report[label] = {sha256:hash, matches:hash === info.outputs[label]}
    await writeMesh(path.join(dir,label+".tifxyz"),info,channels,points)
    if (!report[label].matches) {
      console.warn("Different coordinate digest for "+label+". Recheck geometry before comparing.")
    }
  }
  await fs.writeFile(path.join(dir,"result.json"),JSON.stringify(report,null,2)+"\n",{flag:"wx"})
  console.log(report)
}

if (require.main === module) {
  main(process.argv.slice(2)).catch(err => {
    console.error(err.message)
    process.exitCode = 1
  })
}

module.exports = {tiles,unpack,inputs,decode,reconstruct,writeMesh,download,s3,digest,checkLayout}
