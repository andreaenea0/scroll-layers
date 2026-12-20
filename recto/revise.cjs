// Make a review copy of a native VC3D growth step. The two inputs are
// unmodified directories exported before and after extending one edge.
"use strict"

const fs = require("node:fs/promises")
const path = require("node:path")
const {randomUUID} = require("node:crypto")
const scans = require("./scans.json")
const {emptyChannel,decodeChannel,decodeMask} = require("./tiff.cjs")
const {openVolume} = require("./extend.cjs")
const {digest} = require("./example.cjs")
const {revise} = require("./changes.cjs")

function maskAt(layer,w,h,required) {
  if (!layer) return () => required
  const dx = layer.w/w, dy = layer.h/h
  if (!Number.isInteger(dx) || !Number.isInteger(dy)) throw new Error("Unaligned mask dimensions")
  return j => {
    const x = (j%w)*dx, y = Math.floor(j/w)*dy
    for (let b = 0; b < dy; b++) for (let a = 0; a < dx; a++) {
      if (layer.data[(y+b)*layer.w+x+a] !== required) return -1
    }
    return required
  }
}

// Zero is an empty cell. One is visible. Two marks excluded cells and
// hidden vertices, including any with a valid underlying coordinate.
function snapshot(channels,mask,exclusions) {
  const {w,h} = channels[0]
  if (channels.some(c => c.w !== w || c.h !== h)) throw new Error("Mismatched XYZ grids")
  const visible = maskAt(mask,w,h,255), allowed = maskAt(exclusions,w,h,0)
  const points = new Float32Array(3*w*h), state = new Uint8Array(w*h)
  for (let j = 0; j < w*h; j++) {
    let empty = true, valid = true
    for (let a = 0; a < 3; a++) {
      const t = points[3*j+a] = channels[a].data[j]
      empty &&= t === -1
      valid &&= Number.isFinite(t) && t > 0
    }
    if (!empty && !valid) throw new Error("Use positive native XYZ or (-1,-1,-1) for empty cells")
    if (allowed(j) !== 0 || (valid && visible(j) !== 255)) state[j] = 2
    else if (valid) state[j] = 1
  }
  return {w,h,points,state}
}

async function read(dir,info) {
  const get = name => fs.readFile(path.join(dir,name))
  const meta = JSON.parse(await fs.readFile(path.join(dir,"meta.json"),"utf8"))
  const volume = info.volume.split("/")[2].split("-")[0]
  if ([meta.volume,meta.volume_id].some(id => id != null && String(id) !== volume)) {
    throw new Error("Wrong native CT volume")
  }
  if (!Array.isArray(meta.scale) || meta.scale.length !== 2) throw new Error("Missing grid scale")
  const step = 47.46/9.362, factor = Math.round(1/(step*meta.scale[0]))
  if (!(factor >= 1 && factor <= 4) ||
      !meta.scale.every(s => Number.isFinite(s) && Math.abs(1/s/factor-step) < .2)) {
    throw new Error("Use a pitch near 5, 10, 15 or 20 native voxels on both axes")
  }
  const items = await fs.readdir(dir,{withFileTypes:true})
  const aux = items.filter(e => /\.tiff?$/i.test(e.name) && !/^[xyz]\.tif$/.test(e.name))
  if (aux.some(e => !e.isFile() || /^(mask|growth_exclusions|[xyz])\.tiff?$/i.test(e.name) &&
      !["mask.tif","growth_exclusions.tif"].includes(e.name))) {
    throw new Error("Check auxiliary TIFF files and channel names")
  }
  const names = aux.map(e => e.name)
  const channel = async n => names.includes(n) ? decodeMask(await get(n)) : null
  const xyz = await Promise.all(["x","y","z"].map(async a => decodeChannel(await get(a+".tif"))))
  const mesh = snapshot(xyz,await channel("mask.tif"),await channel("growth_exclusions.tif"))
  return {...mesh,meta,factor,dir,names}
}

async function write(target,mesh,points) {
  const {w,h} = mesh
  const low = [Infinity,Infinity,Infinity], high = [-Infinity,-Infinity,-Infinity]
  await fs.mkdir(target)
  for (let a = 0; a < 3; a++) {
    const ch = emptyChannel(w,h)
    const v = new DataView(ch.buffer)
    for (let j = 0; j < w*h; j++) {
      const p = points[3*j+a]
      v.setFloat32(272+4*j,p,true)
      if (p === -1) continue
      low[a] = Math.min(low[a],p)
      high[a] = Math.max(high[a],p)
    }
    await fs.writeFile(path.join(target,"xyz"[a]+".tif"),ch,{flag:"wx"})
  }
  for (const n of mesh.names) await fs.copyFile(path.join(mesh.dir,n),path.join(target,n))
  const meta = {...mesh.meta,uuid:randomUUID(),type:"seg",format:"tifxyz",
                bbox:[low,high],tiff_dimensions:[w,h]}
  await fs.writeFile(path.join(target,"meta.json"),JSON.stringify(meta,null,2)+"\n",{flag:"wx"})
}

async function main(args) {
  const opt = args.at(-1)
  const mode = opt === "--calibrate" ? true : "carry"
  if (opt === "--calibrate" || opt === "--carry") args = args.slice(0,-1)
  const [id,approved,grown,direction,folder,flag,cache] = args
  if (!Object.hasOwn(scans,id) || !folder || !["right","left","down","up"].includes(direction) ||
      args.length > 7 || !(flag === "--fetch" || (flag === "--offline" && cache))) {
    throw new Error("Usage: node recto/revise.cjs "+Object.keys(scans).join("|")+" BEFORE AFTER right|left|up|down " +
                    "NEW_DIR (--fetch [CACHE] | --offline CACHE) [--carry | --calibrate]")
  }
  const info = scans[id]
  const before = await read(approved,info), after = await read(grown,info)
  if (before.factor !== after.factor ||
      before.meta.scale.some((s,i) => Math.abs(s-after.meta.scale[i]) > 1e-6)) {
    throw new Error("Grid pitch changed between snapshots")
  }
  for (const n of before.names) {
    if (!after.names.includes(n)) throw new Error("Channel missing from the proposal: "+n)
  }
  await fs.mkdir(path.dirname(folder),{recursive:true})
  await fs.mkdir(folder)
  const grid = await openVolume(info,cache,flag === "--fetch")
  const out = await revise(before,after,direction,after.factor,grid,mode)
  if (grid.stats().outside) throw new Error("Region outside the CT scan")
  const {result,offset,approved:locked,added,skipped,shifts} = out
  const n = shifts.length
  if (!n) throw new Error("No eligible new edge. Check direction, mask and measured support.")
  const {j,distance} = shifts.at(-1)
  const xyz = Array.from(result.slice(3*j,3*j+3))
  const report = {source:info.name,direction,mode:mode === true ? "calibrate" : mode,
                  dimensions:[after.w,after.h],offset,subdivisions:after.factor,
                  approved:locked,added,adjusted:n,skipped,
                  shiftVoxels:{median:shifts[Math.floor(n/2)].distance,
                               p95:shifts[Math.floor(.95*n)].distance,max:distance},
                  largest:{column:j%after.w,row:Math.floor(j/after.w),xyz,
                           focus:xyz.map(Math.round).join(", ")},
                  sha256:digest(new Uint8Array(result.buffer))}
  await write(path.join(folder,"review.tifxyz"),after,result)
  await fs.writeFile(path.join(folder,"result.json"),JSON.stringify(report,null,2)+"\n",{flag:"wx"})
  console.log(report)
}

if (require.main === module) {
  main(process.argv.slice(2)).catch(err => {
    console.error(err.message)
    process.exitCode = 1
  })
}

module.exports = {main,read,write,snapshot}
