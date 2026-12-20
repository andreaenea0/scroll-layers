// Refit an extension from GrowPatch or another tracer against native CT.
// The approved and provisional TIFXYZ files must be on the same grid.
"use strict"

const fs = require("node:fs/promises")
const path = require("node:path")
const {cases} = require("./cases.json")
const {openVolume,band,readBand} = require("./extend.cjs")
const {writeMesh,digest} = require("./example.cjs")
const {decodeChannel,emptyChannel} = require("./tiff.cjs")
const {refit} = require("./solver.cjs")

function continuation(approved, channels) {
  const {points,targets,known,dimensions:[w,h],shift} = approved
  const layers = channels.map(decodeChannel)
  if (shift.some(Boolean) || layers.some(l => l.w !== w || l.h !== h)) {
    throw new Error("Provide two aligned TIFXYZ grids, with space for the extension")
  }
  const moving = new Uint8Array(w*h)
  for (const column of targets) for (const j of column) moving[j] = 1
  let locked = 0
  for (let j = 0; j < moving.length; j++) {
    if (moving[j]) continue
    for (let k = 0; k < 3; k++) {
      if (layers[k].data[j] !== points[3*j+k]) {
        throw new Error("The provisional surface must match the measured band and empty margin")
      }
    }
    if (points[3*j] > 0) locked++
  }
  if (locked !== known) throw new Error("Invalid overlap with measured coordinates")
  return targets.map(column => column.map(j => layers.map(l => l.data[j])))
}

async function adjust(info, measured, proposed, grid, folder) {
  const {direction,count} = info
  const approved = band(measured,direction,count)
  const {points,columns,targets,known,dimensions} = approved
  const draft = continuation(approved,proposed)
  const start = performance.now()
  const solution = await refit(grid,columns,draft,info.calibrate)
  const secondsWithCT = (performance.now()-start)/1000
  const stats = grid.stats()
  if (stats.outside) throw new Error("Sampled outside the scan. Verify registration and extent.")
  const out = points.slice()
  const moves = []
  for (let i = 0; i < targets.length; i++) {
    targets[i].forEach((j,k) => {
      const q = solution[i][k]
      moves.push(Math.hypot(...q.map((v,a) => v-draft[i][k][a])))
      out.set(q,3*j)
    })
  }
  moves.sort((a,b) => a-b)
  const cells = moves.length
  const report = {source:info.name, calibrated:!!info.calibrate, carry:info.calibrate === "carry",
                  direction, count, measured:known, proposed:cells,
                  dimensions, secondsWithCT, ...stats,
                  shiftVoxels:{median:moves[Math.floor(cells/2)],
                               p95:moves[Math.floor(.95*cells)], max:moves.at(-1)},
                  refined:{sha256:digest(new Uint8Array(out.buffer))}}
  const header = emptyChannel(...dimensions)
  await writeMesh(path.join(folder,"refined.tifxyz"),{...info,known,cells},[header,header,header],out)
  await fs.writeFile(path.join(folder,"result.json"),JSON.stringify(report,null,2)+"\n",{flag:"wx"})
  return report
}

async function main(args) {
  const calibrate = args.at(-1) === "--carry" ? "carry" : args.at(-1) === "--calibrate"
  if (calibrate) args = args.slice(0,-1)
  const [id, source, proposal, direction, n, folder, flag, cache] = args, count = Number(n)
  if (!Object.hasOwn(cases,id) || !["right","left","down","up"].includes(direction) ||
      !Number.isInteger(count) || count < 1 || count > 512 || !folder || args.length > 8 ||
      !(flag === "--fetch" || (flag === "--offline" && cache))) {
    throw new Error("Usage: node recto/refit.cjs 139|211 BAND PROPOSAL right|down|left|up COUNT " +
                    "NEW_DIR (--fetch [CACHE] | --offline CACHE) [--calibrate | --carry]")
  }
  const info = {...cases[id],direction,count,calibrate}
  const measured = await readBand(source,info), proposed = await readBand(proposal,info)
  await fs.mkdir(path.dirname(folder),{recursive:true})
  await fs.mkdir(folder)
  const grid = await openVolume(info,cache,flag === "--fetch")
  console.log(await adjust(info,measured,proposed,grid,folder))
}

if (require.main === module) {
  main(process.argv.slice(2)).catch(err => {
    console.error(err.message)
    process.exitCode = 1
  })
}

module.exports = {adjust,continuation,main}
