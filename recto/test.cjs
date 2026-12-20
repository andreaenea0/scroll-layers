// No network or reference mesh required. Run with node recto/test.cjs.
"use strict"

const assert = require("node:assert/strict")
const {band} = require("./extend.cjs")
const {decodeChannel,emptyChannel} = require("./tiff.cjs")
const {grow,growTiled,refit} = require("./solver.cjs")
const {continuation} = require("./refit.cjs")
const {makeGrid} = require("./grid.cjs")
const {agreement,persistentOffset} = require("./calibrate.cjs")

// Write the same 8 by 6 band with each of four rotations. The local
// frame and all proposed native coordinates should remain unchanged.
function patch(direction) {
  const horizontal = direction === "left" || direction === "right"
  const w = horizontal ? 6 : 8, h = horizontal ? 8 : 6
  const files = [0,1,2].map(() => emptyChannel(w,h))
  const views = files.map(f => new DataView(f.buffer))
  const index = {
    right: (x,y) => (7-x)*6+y,
    down: (x,y) => y*8+x,
    left: (x,y) => x*6+5-y,
    up: (x,y) => (5-y)*8+7-x
  }[direction]
  for (let x = 0; x < 8; x++) for (let y = 0; y < 6; y++) {
    const xyz = [96+5.06943*x,104+5.06943*y,128]
    views.forEach((v,a) => v.setFloat32(272+4*index(x,y),xyz[a],true))
  }
  return files
}

async function test() {
  const base = band(patch("down"),"down",6)
  assert.equal(base.known,48)
  for (const dir of ["down","up","left","right"]) {
    const a = band(patch(dir),dir,6)
    assert.deepEqual(a.columns,base.columns)
    const targets = new Set(a.targets.flat())
    assert.equal(targets.size,48)
    for (const j of targets) assert.equal(a.points[3*j],-1)
  }

  const gap = patch("down")
  for (const f of gap) new DataView(f.buffer).setFloat32(272+4*17,-1,true)
  assert.throws(() => band(gap,"down",6),/consecutive/)
  assert.throws(() => decodeChannel(gap[0].subarray(0,200)))

  const grid = makeGrid([256,256,256],[2,2,4],([x,y,z]) =>
    new Uint8Array(128**3).fill(10+x+2*y+4*z))
  const streamed = await growTiled(grid,base.columns,6)
  assert.equal(grid.stats().blocks,8)
  assert.equal(grid.stats().outside,0)
  assert.equal(grid.sample(127,127,126),13.5)
  assert.deepEqual(streamed,grow(grid.sample,base.columns,6))
  const revised = await refit(grid,base.columns,streamed.draft)
  assert.equal(revised.length,8)
  for (const column of revised) {
    assert.equal(column.length,6)
    for (const p of column) assert.equal(p.every(Number.isFinite),true)
  }
  const store = {...grid,native:() => makeGrid([256,256,256],[1,1,1],
    ([x,y,z]) => new Uint8Array(128**3).fill(115+x+y+8*z))}
  assert.equal(agreement(.8,-.4),0)
  assert.equal(agreement(-.5,-1),-1)
  assert.equal(agreement(3,2),1.75)
  const front = {size:2,count:25,rim:[5,6]}
  const shifts = new Float64Array(62).fill(-10)
  const values = new Float64Array(62).fill(10)
  for (let i = 0; i < 2; i++) for (let d = 0; d < 24; d++) {
    const j = (front.rim[i]+d)*2+i
    shifts[j] = 1
    values[j] = 1.5
  }
  assert.equal(persistentOffset(front,shifts,values,1),1)
  const carried = await refit(store,base.columns,streamed.draft,"carry")
  assert.equal(carried.flat(2).every(Number.isFinite),true)
  const adjusted = await refit(store,base.columns,streamed.draft,true)
  for (const [i,line] of adjusted.entries()) for (let k = 0; k < line.length; k++) {
    const shift = Math.hypot(...line[k].map((v,a) => v-streamed.draft[i][k][a]))
    assert.equal(shift <= 6.00001,true)
  }
  const aligned = [0,1,2].map(axis => {
    const raw = emptyChannel(...base.dimensions)
    const view = new DataView(raw.buffer)
    for (let i = 0; i < base.points.length/3; i++) {
      view.setFloat32(272+4*i,base.points[3*i+axis],true)
    }
    base.targets.forEach((column,i) => column.forEach((j,k) => {
      view.setFloat32(272+4*j,streamed.draft[i][k][axis],true)
    }))
    return raw
  })
  const proposal = continuation(base,aligned)
  assert.equal(proposal[0].length,6)
  new DataView(aligned[0].buffer).setFloat32(272,17,true)
  assert.throws(() => continuation(base,aligned),/measured band/)
  console.log("Rotations, TIFF validity, tiled growth and pinned refitting passed")
}

test().catch(error => {
  console.error(error)
  process.exitCode = 1
})
