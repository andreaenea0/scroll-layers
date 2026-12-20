// A provisional grid and the approved edge may sit at different depths
// in the same sheet. Measure the difference on the original intensity
// scale, without assuming that either grid passes through the peak.
"use strict"

function normal(p0,p1,q0,q1) {
  const x = p1[0]-p0[0], y = p1[1]-p0[1], z = p1[2]-p0[2]
  const u = q1[0]-q0[0], v = q1[1]-q0[1], w = q1[2]-q0[2]
  const a = y*w-z*v, b = z*u-x*w, c = x*v-y*u
  const length = Math.hypot(a,b,c)
  return length > 1e-8 ? [a/length,b/length,c/length] : [0,0,0]
}

const weights = Float64Array.from({length:33},(_,i) => Math.exp(-.5*((i-16)/2.6)**2))

function center(sample,p,n) {
  let total = 0, moment = 0
  for (let d = -16; d <= 16; d++) {
    const value = sample(p[0]+d*n[0],p[1]+d*n[1],p[2]+d*n[2])
    const weight = weights[d+16]*Math.max(0,value-100)
    total += weight
    moment += d*weight
  }
  return total > 0 ? moment/total : 0
}

// Normalized convolution over the actual support, including ragged rims.
function smooth(values,valid,size) {
  const n = values.length
  const a = new Float64Array(n), b = new Float64Array(n), out = new Float64Array(n)
  const f = Array.from({length:12},(_,i) => Math.exp(-.5*(i/4)**2))
  for (let j = 0; j < n; j++) {
    const lo = j-j%size
    for (let i = Math.max(lo,j-11); i <= Math.min(lo+size-1,j+11); i++) {
      if (!valid[i]) continue
      const w = f[Math.abs(i-j)]
      a[j] += w*values[i]
      b[j] += w
    }
  }
  for (let j = 0; j < n; j++) {
    if (!valid[j]) continue
    let total = 0, mass = 0
    for (let k = -11; k <= 11; k++) {
      const i = j+k*size
      if (i < 0 || i >= n) continue
      total += f[Math.abs(k)]*a[i]
      mass += f[Math.abs(k)]*b[i]
    }
    out[j] = total/mass
  }
  return out
}

// A systematic depth error can persist beyond the part of the surface
// supported by the rim. Estimate it on the first strip only. The profile
// shifts and centroid displacement must favor the same direction.
function agreement(centroid,shift) {
  const sign = Math.sign(centroid)
  return sign*Math.min(1.75,2*Math.abs(centroid),1.6*Math.max(0,sign*shift))
}

function persistentOffset({size,rim,count,lengths},flow,values,base) {
  const width = Math.min(24,count)
  let a = 0, b = 0, cells = 0
  for (let i = 0; i < size; i++) for (let d = 0; d < width; d++) {
    if (lengths && d >= lengths[i]) break
    cells++
    const j = (rim[i]+d)*size+i
    a += values[j]
    b += flow[j]
  }
  return cells ? agreement(a/cells-base,b/cells) : 0
}

async function calibrate(grid,front,flow,carry = false) {
  const {size,last,T,rim,count,lengths,starts} = front
  const n = size*last, values = new Float64Array(n), valid = new Uint8Array(n)
  const lo = i => starts ? starts[i] : Math.max(1,rim[i]-5)
  const hi = i => rim[i]+(lengths ? lengths[i] : count)
  const at = (r,i) => T[Math.max(lo(i),Math.min(hi(i),r))][i]
  let measured = 0, approved = 0, proposed = 0, moved = 0
  for (let start = 1; start <= last; start += 12) {
    await grid.prepare(T.slice(start,start+12).flat(),18)
    for (let r = start; r < Math.min(start+12,last+1); r++) {
      for (let i = 0; i < size; i++) {
        if (r < lo(i) || r > hi(i)) continue
        const j = (r-1)*size+i
        const axis = normal(at(r,Math.max(i-1,0)),at(r,Math.min(i+1,size-1)),
                            at(r-1,i),at(r+1,i))
        values[j] = center(grid.sample,T[r][i],axis)
        valid[j] = 1
        if (r <= rim[i]) {
          measured += values[j]
          approved++
        } else {
          proposed += values[j]
          moved++
        }
      }
    }
  }
  if (grid.stats().outside) throw new Error("Calibration reached outside the native scan")
  const base = measured/approved, mean = proposed/moved
  const local = smooth(values,valid,size)
  const offset = carry ? persistentOffset(front,flow,values,base) : 0
  const out = new Float64Array(n)
  for (let i = 0; i < size; i++) for (let d = 1; d <= (lengths ? lengths[i] : count); d++) {
    const j = (rim[i]+d-1)*size+i
    // Use the pooled offset for stability and a local term for depth
    // changes within the patch. Taper at the seam and far from the anchors.
    const delta = .85*(.7*mean+.3*local[j]-base)
    const fade = (1-Math.exp(-d/3))*Math.exp(-((d/70)**2))
    let shift = fade*Math.max(-3,Math.min(3,delta))
    if (carry) {
      // As support from the boundary fades, retain only the agreed
      // direction and adapt to the local change from the strip mean.
      const far = 1-Math.exp(-((d/48)**2))
      shift += far*(offset+.55*(local[j]-mean))
      shift = Math.max(-3,Math.min(3,shift))
    }
    out[j] = .30*flow[j]+shift
  }
  return out
}

module.exports = {calibrate,center,agreement,persistentOffset}
