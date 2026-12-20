// Match an approved VC3D grid to the same grid after growing one edge.
// All editing is confined to the added vertices of the proposal.
"use strict"

const {fitRegion} = require("./solver.cjs")

// Only exact equality of world coordinates can register padding.
// For all four directions rotate the chart without flipping handedness.
function registration(before,after) {
  const {w,h,state,points} = before
  const dx = after.w-w, dy = after.h-h
  if (dx < 0 || dy < 0) throw new Error("The new snapshot crops the old grid")
  const seed = state.indexOf(1)
  if (seed < 0) throw new Error("No approved vertices")
  function same(i,j) {
    return points[3*i] === after.points[3*j] &&
           points[3*i+1] === after.points[3*j+1] &&
           points[3*i+2] === after.points[3*j+2]
  }
  let offset
  for (let v = 0; v <= dy; v++) for (let u = 0; u <= dx; u++) {
    function dst(i) { return (Math.floor(i/w)+v)*after.w+i%w+u }
    if (!same(seed,dst(seed))) continue
    let ok = true
    for (let i = 0; i < state.length; i++) {
      if (!state[i]) continue
      const j = dst(i)
      if (state[i] !== after.state[j] || !same(i,j)) {
        ok = false
        break
      }
    }
    if (!ok) continue
    if (offset) throw new Error("Ambiguous grid alignment")
    offset = [u,v]
  }
  if (!offset) throw new Error("Approved or protected coordinates changed between snapshots")
  const old = new Uint8Array(after.w*after.h)
  for (let y = 0; y < h; y++) {
    old.set(state.subarray(y*w,(y+1)*w),(y+offset[1])*after.w+offset[0])
  }
  return {offset,old}
}

function axes(w,h,direction) {
  switch (direction) {
    case "right": return {width:h,height:w,key:(i,r) => (h-1-i)*w+r}
    case "left": return {width:h,height:w,key:(i,r) => i*w+w-1-r}
    case "down": return {width:w,height:h,key:(i,r) => r*w+i}
    case "up": return {width:w,height:h,key:(i,r) => (h-1-r)*w+w-1-i}
    default: throw new Error("Expected one of right, left, down or up")
  }
}

function strips(after,old,direction,factor) {
  const {width,height,key} = axes(after.w,after.h,direction)
  const runs = []
  for (let i = 0; i < width; i++) {
    let edge = height-1
    while (edge >= 0 && old[key(i,edge)] !== 1) edge--
    if (edge < 0) continue
    let first = edge, end = edge
    while (first > 0 && old[key(i,first-1)] === 1) first--
    while (end+1 < height && after.state[key(i,end+1)] === 1) end++
    if (end === edge || factor*(edge-first) < 4) continue
    const run = runs.at(-1), prev = run?.at(-1)
    // Keep an actual common support for transverse interpolation.
    if (!prev || prev.i !== i-1 ||
        factor*(Math.min(prev.edge,edge)-Math.max(first,prev.first)) < 4 ||
        Math.abs(prev.edge-edge)*factor > 12) runs.push([])
    runs.at(-1).push({i,first,edge,end})
  }
  return {runs,key}
}

// The native 20-voxel grid is sampled at quarter steps during fitting.
// Interpolate only inside faces of the same visible surface. Each original
// node is represented exactly, including nodes at a partial walk's end.
function frontOf(lines,key,points,factor) {
  const size = (lines.length-1)*factor+1
  const cols = []
  for (let i = 0; i < size; i++) {
    const a = lines[Math.floor(i/factor)], b = lines[Math.ceil(i/factor)]
    const edge = factor*Math.min(a.edge,b.edge)
    const first = Math.max(factor*Math.max(a.first,b.first),edge-5)
    const end = factor*Math.min(a.end,b.end)
    cols.push({a,b,u:(i%factor)/factor,first,edge,end})
  }
  const start = Math.min(...cols.map(c => c.first))
  const last = Math.max(...cols.map(c => c.end))-start+1
  if (size < 5 || size > 1024 || last*size > 150000 || last > 640) {
    throw new Error("Split the proposed edge into smaller regions")
  }
  const starts = cols.map(c => c.first-start+1)
  const rim = cols.map(c => c.edge-start+1)
  const lengths = cols.map(c => c.end-c.edge)
  const count = Math.max(...lengths)
  function sample(c,r) {
    const pos = Math.max(c.first,Math.min(c.end,r))/factor
    const l = Math.floor(pos), m = Math.ceil(pos), v = pos-l
    const {a,b,u} = c
    const j = 3*key(a.i,l), k = 3*key(a.i,m), p = 3*key(b.i,l), q = 3*key(b.i,m)
    return [0,1,2].map(d =>
      (1-u)*((1-v)*points[j+d]+v*points[k+d])+u*((1-v)*points[p+d]+v*points[q+d]))
  }
  const T = [null]
  for (let j = 0; j < last; j++) T.push(cols.map(c => sample(c,j+start)))
  return {T,size,last,starts,rim,lengths,count}
}

async function revise(before,after,direction,factor,grid,mode = "carry") {
  if (!Number.isInteger(factor) || factor < 1 || factor > 4) throw new Error("Check grid pitch")
  const {offset,old} = registration(before,after)
  const {runs,key} = strips(after,old,direction,factor)
  const result = after.points.slice(), shifts = []
  let added = 0, approved = 0
  for (let j = 0; j < old.length; j++) {
    if (old[j] === 1) approved++
    if (!old[j] && after.state[j] === 1) added++
  }
  for (const run of runs) {
    if ((run.length-1)*factor < 4) continue
    const front = frontOf(run,key,after.points,factor)
    const fitted = await fitRegion(grid,front,mode)
    for (let i = 0; i < run.length; i++) {
      const {edge,end} = run[i]
      for (let r = edge+1; r <= end; r++) {
        const j = key(run[i].i,r)
        if (old[j] || after.state[j] !== 1) throw new Error("Outside the new area")
        const p = fitted[i*factor][(r-edge)*factor-1]
        if (!p.every(v => Number.isFinite(v) && v > 0)) throw new Error("Invalid correction")
        result.set(p,3*j)
        const distance = Math.hypot(...p.map((v,k) => v-after.points[3*j+k]))
        shifts.push({j,distance})
      }
    }
  }
  shifts.sort((a,b) => a.distance-b.distance)
  return {result,shifts,offset,approved,added,skipped:added-shifts.length}
}

module.exports = {axes,registration,strips,frontOf,revise}
