// Extend a consecutive approved band of native XYZ coordinates.
// This command only sends public CT block requests to the data server.
// Coordinates, traces and results stay local.
"use strict"

const fs = require("node:fs/promises")
const path = require("node:path")
const {randomUUID} = require("node:crypto")
const {cases} = require("./cases.json")
const {download, s3, checkLayout, inputs, writeMesh, digest} = require("./example.cjs")
const {makeGrid} = require("./grid.cjs")
const {decodeChannel, emptyChannel} = require("./tiff.cjs")
const {growTiled} = require("./solver.cjs")

// Only request public 128^3 level-zero blocks near the evolving surface.
// Network use requires an explicit --fetch. Cached tiles can be reused
// during review without contacting S3 again.
async function openVolume(info, cache, online) {
  async function get(name, size, sparse = false) {
    const key = info.volume+name
    const file = cache && path.join(cache,key)
    if (file) {
      try {
        const bytes = await fs.readFile(file)
        if (sparse && bytes.length !== size) throw new Error("Truncated CT cache block")
        return bytes
      } catch (e) {
        if (e.code !== "ENOENT") throw e
      }
    }
    if (!online) throw new Error("Missing "+key+" in the offline cache")
    const data = await download(s3+key,size,sparse ? key : undefined)
    if (sparse && data.length !== size) throw new Error("Truncated native CT block")
    if (file) {
      await fs.mkdir(path.dirname(file),{recursive:true})
      const temp = file+"."+randomUUID()+".partial"
      await fs.writeFile(temp,data,{flag:"wx"})
      await fs.rename(temp,file)
    }
    return data
  }
  const header = JSON.parse(new TextDecoder().decode(await get(".zarray",65536)))
  checkLayout(header)
  const getBlock = ([x,y,z]) => get([z,y,x].join("/"),128**3,true)
  const grid = makeGrid(header.shape,info.step,getBlock)
  grid.native = () => makeGrid(header.shape,[1,1,1],getBlock)
  return grid
}

function band(channels,direction,count) {
  const layers = channels.map(decodeChannel)
  const {w,h} = layers[0]
  if (layers.some(a => a.w !== w || a.h !== h)) throw new Error("Mismatched XYZ grids")
  let xmin = w, xmax = -1, ymin = h, ymax = -1
  const p = new Float32Array(w*h*3)
  for (let j = 0; j < w*h; j++) {
    for (let k = 0; k < 3; k++) p[3*j+k] = layers[k].data[j]
    const [x,y,z] = p.subarray(3*j,3*j+3)
    if (x === -1 && y === -1 && z === -1) continue
    if (!(x > 0 && y > 0 && z > 0 && Number.isFinite(x+y+z))) {
      throw new Error("Use positive XYZ or (-1,-1,-1) for empty cells")
    }
    const a = j%w, b = Math.floor(j/w)
    xmin = Math.min(xmin,a)
    xmax = Math.max(xmax,a)
    ymin = Math.min(ymin,b)
    ymax = Math.max(ymax,b)
  }
  if (xmax < 0) throw new Error("Empty measured band")

  // Keep the original frame if there is space. Otherwise append or
  // prepend exactly enough empty cells. World positions never move.
  const du = direction === "left" ? Math.max(0,count-xmin) : 0
  const dv = direction === "up" ? Math.max(0,count-ymin) : 0
  const width = w+du+(direction === "right" ? Math.max(0,xmax+count+1-w) : 0)
  const height = h+dv+(direction === "down" ? Math.max(0,ymax+count+1-h) : 0)
  if (width*height > 8e6) throw new Error("Use a smaller patch")
  const points = new Float32Array(3*width*height).fill(-1)
  for (let y = 0; y < h; y++) {
    points.set(p.subarray(y*w*3,(y+1)*w*3),3*((y+dv)*width+du))
  }
  const dimensions = [width,height]
  const {columns,targets,known} = inputs({dimensions,direction,count},points)
  return {points,columns,targets,known,dimensions,shift:[du,dv]}
}

async function extend(info, channels, grid, folder) {
  const {direction,count} = info
  const {points,columns,targets,known,dimensions,shift} = band(channels,direction,count)
  const cells = columns.length*count
  const start = performance.now()
  const result = await growTiled(grid,columns,count)
  const secondsWithCT = (performance.now()-start)/1000
  const stats = grid.stats()
  if (stats.outside) throw new Error("Sampled outside the scan. Verify registration and extent.")
  const report = {source:info.name, direction, count, measured:known, proposed:cells,
                  dimensions, shift, secondsWithCT, ...stats}
  const out = Array(3).fill(emptyChannel(...dimensions))
  for (const [label,lines] of Object.entries(result)) {
    const full = points.slice()
    for (let i = 0; i < targets.length; i++) {
      targets[i].forEach((j,k) => full.set(lines[i][k],3*j))
    }
    report[label] = {sha256:digest(new Uint8Array(full.buffer))}
    await writeMesh(path.join(folder,label+".tifxyz"),{...info,known,cells},out,full)
  }
  await fs.writeFile(path.join(folder,"result.json"),JSON.stringify(report,null,2)+"\n",{flag:"wx"})
  return report
}

async function readBand(source,info) {
  const items = await fs.readdir(source)
  if (items.some(f => /^mask\./i.test(f))) throw new Error("Apply the mask to XYZ before growing")
  const meta = JSON.parse(await fs.readFile(path.join(source,"meta.json"),"utf8"))
  if (!Array.isArray(meta.scale) || meta.scale.length !== 2 ||
      !meta.scale.every(v => Number.isFinite(v) && Math.abs(1/v-47.46/9.362) < .1)) {
    throw new Error("Expected a grid pitch near 5.07 native voxels")
  }
  if (meta.volume && meta.volume !== info.volume.split("/")[2].split("-")[0]) {
    throw new Error("Input and CT volume IDs disagree")
  }
  return Promise.all(["x","y","z"].map(a => fs.readFile(path.join(source,a+".tif"))))
}

async function main(args) {
  const [id, source, direction, n, folder, flag, cache] = args, count = Number(n)
  if (!Object.hasOwn(cases,id) || !["right","left","down","up"].includes(direction) ||
      !Number.isInteger(count) || count < 1 || count > 512 || !folder || args.length > 7 ||
      !(flag === "--fetch" || (flag === "--offline" && cache))) {
    throw new Error("Usage: node recto/extend.cjs 139|211 BAND right|down|left|up COUNT NEW_DIR " +
                    "(--fetch [CACHE] | --offline CACHE)")
  }
  const info = {...cases[id],direction,count}
  const channels = await readBand(source,info)
  await fs.mkdir(path.dirname(folder),{recursive:true})
  await fs.mkdir(folder)
  const grid = await openVolume(info,cache,flag === "--fetch")
  console.log(await extend(info,channels,grid,folder))
}

if (require.main === module) {
  main(process.argv.slice(2)).catch(err => {
    console.error(err.message)
    process.exitCode = 1
  })
}

module.exports = {band,openVolume,extend,readBand,main}
