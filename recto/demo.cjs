// Replay one released GrowPatch proposal with native CT. No reference
// coordinates for the proposed region are included. See fixtures/README.md.
"use strict"

const fs = require("node:fs/promises")
const path = require("node:path")
const {cases} = require("./cases.json")
const {writeMesh,digest} = require("./example.cjs")
const {emptyChannel} = require("./tiff.cjs")
const {main:refit} = require("./refit.cjs")

const expected = [
  "5d0188d487fdff61859e07da4400318afdddd2361c54d397940b2b6b4d0ff47a",
  "8432cc4fe1ceb0e4a264a0c56e02ec8fa4e41d3a9dec331e5dc5d9261df34489",
  "a91d07091d79e5592cd84ab7998d40d9c40994716bf4de82b3398ac028ea791a"
]

function unpack(csv) {
  const values = csv.trim().split("\n")
  if (values.length !== 40*80) throw new Error("Missing coordinates in w058.csv")
  const known = new Float32Array(144*144*3).fill(-1)
  const proposal = known.slice()
  for (const [i,line] of values.entries()) {
    const xyz = line.split(",").map(Number)
    if (xyz.length !== 3 || xyz.some(t => !Number.isFinite(t) || t <= 0)) {
      throw new Error("Invalid point at line "+(i+1))
    }
    const row = 52+Math.floor(i/80), col = 12+i%80
    const j = 3*(144*row+col)
    if (col < 52) known.set(xyz,j)
    proposal.set(xyz,j)
  }
  return [known,proposal].map((points,i) => {
    if (digest(new Uint8Array(points.buffer)) !== expected[i]) throw new Error("Input digest mismatch")
    return points
  })
}

async function main(args) {
  const [folder,flag,cache] = args
  if (!folder || args.length > 3 || !(flag === "--fetch" || (flag === "--offline" && cache))) {
    throw new Error("Usage: node recto/demo.cjs NEW_DIR (--fetch [CACHE] | --offline CACHE)")
  }
  const csv = await fs.readFile(path.join(__dirname,"fixtures","w058.csv"),"utf8")
  const grids = unpack(csv)
  const paths = ["approved.tifxyz","growpatch.tifxyz"].map(n => path.join(folder,n))
  const header = emptyChannel(144,144)
  await fs.mkdir(path.dirname(folder),{recursive:true})
  await fs.mkdir(folder)
  for (const [i,points] of grids.entries()) {
    await writeMesh(paths[i],{...cases[139],cells:i*1600},[header,header,header],points)
  }
  const out = path.join(folder,"after")
  await refit(["139",...paths,"right","40",out,flag,cache || path.join(folder,"ct"),"--calibrate"])
  const report = JSON.parse(await fs.readFile(path.join(out,"result.json"),"utf8"))
  if (report.refined.sha256 !== expected[2]) {
    throw new Error("Output digest differs from the published run. Check the CT cache and geometry.")
  }
  console.log("Matched the published result. Compare",paths[1],"and",path.join(out,"refined.tifxyz"))
}

if (require.main === module) {
  main(process.argv.slice(2)).catch(err => {
    console.error(err.message)
    process.exitCode = 1
  })
}

module.exports = {unpack,main}
