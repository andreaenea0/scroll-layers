// Trace a recto surface in CT. All coordinates are native XYZ, including
// the result. The sample values are the scan's original unsigned bytes.
// The caller supplies only an approved edge and a grayscale CT crop.
//
// The three axes of the moving frame are the direction along the edge,
// the direction of growth and their cross product (in this order).
// A rim is allowed to end at a different row in each column.
"use strict"

const add = (a, b, scale = 1) => a.map((v, i) => v + scale * b[i])
const sub = (a, b) => add(a, b, -1)
const norm = a => Math.hypot(...a)
const unit = a => a.map(v => v / Math.max(1e-10, norm(a)))
const dot = (a, b) => a.reduce((s, v, i) => s + v * b[i], 0)
const cross = ([a, b, c], [d, e, f]) => [b*f - c*e, c*d - a*f, a*e - b*d]
const clip = (v, radius) => Math.max(-radius, Math.min(radius, v))
const pitch = 5.06943

// A stack of native YZ sections indexed by X. Samples outside the crop
// are zero, as for the background outside these masked public scans.
function sampler(bytes, {shape, origin, step}) {
  const [nx, ny, nz] = shape
  const [ox, oy, oz] = origin
  const [dx, dy, dz] = step
  if (bytes.length !== nx*ny*nz || !(bytes instanceof Uint8Array) ||
      shape.length !== 3 || !shape.every(x => Number.isInteger(x) && x >= 2) ||
      step.length !== 3 || !step.every(x => Number.isFinite(x) && x > 0) ||
      origin.length !== 3 || !origin.every(Number.isFinite)) {
    throw new Error("Check CT crop, step and origin")
  }
  const jump = ny*nz
  return function sample(x, y, z) {
    x = (x - ox) / dx
    y = (y - oy) / dy
    z = (z - oz) / dz
    if (x < 0 || x >= nx-1 || y < 0 || y >= ny-1 || z < 0 || z >= nz-1) return 0
    const i = x|0, j = y|0, k = z|0
    const a = x-i, b = y-j, c = z-k
    const d = i*jump + j + k*ny, e = d+jump
    return (1-a) * ((1-c)*((1-b)*bytes[d] + b*bytes[d+1]) +
                        c*((1-b)*bytes[d+ny] + b*bytes[d+ny+1])) +
              a * ((1-c)*((1-b)*bytes[e] + b*bytes[e+1]) +
                        c*((1-b)*bytes[e+ny] + b*bytes[e+ny+1]))
  }
}

function gaussian(sd) {
  return Array.from({length: Math.ceil(sd*2.7)+1}, (_, j) => Math.exp(-.5*(j/sd)**2))
}

function along(row, weights) {
  return row.map((q, i) => {
    let mass = 0
    const out = q.map(() => 0)
    const end = Math.min(row.length, i+weights.length)
    for (let j = Math.max(0, i+1-weights.length); j < end; j++) {
      const w = weights[Math.abs(j-i)]
      mass += w
      for (let k = 0; k < q.length; k++) out[k] += w*row[j][k]
    }
    return out.map(x => x / mass)
  })
}

// Sample a short tangent-normal section at the active edge. The dominant
// CT gradient estimates the angle. A nearby dark-to-light transition
// can steer the front part of the way back towards the recto.
function sectionReader(sample) {
  const step = 1.5, side = 18, width = 2*side + 1, count = 9
  const raw = new Float64Array(count*width)
  const smooth = new Float64Array(count*width)
  const weights = Float64Array.from({length: raw.length}, (_, i) =>
    Math.exp(-.5*(((i%width-side)*step+1.5)/15)**2
             -.5*(((Math.floor(i/width)-3)*2-pitch*.5)/3.75)**2))
  return function read(p, forward, n) {
    let j = 0
    for (let a = -3; a < count-3; a++) {
      const [x,y,z] = add(p, forward, 2*a)
      for (let i = -side; i <= side; i++) {
        const d = step*i
        raw[j++] = sample(x+d*n[0], y+d*n[1], z+d*n[2])
      }
    }
    for (let i = 1; i < raw.length-1; i++) {
      smooth[i] = raw[i] + .25*(raw[i-1]+raw[i+1]-2*raw[i])
    }
    let nn = 0, nf = 0, ff = 0, center = 0, mass = 0
    for (let i = 1; i < count-1; i++) {
      const u = (i-3)*2
      for (let l = 2; l < width-2; l++) {
        const j = i*width + l
        const a = (smooth[j+1]-smooth[j-1]) / (2*step)
        const b = (smooth[j+width]-smooth[j-width]) * .25
        const w = weights[j] / (165+a*a+b*b)
        nn += a*a*w
        ff += b*b*w
        nf += a*b*w
        const d = (l-side)*step
        if (Math.abs(d) < 9 && i >= 4) {
          const edge = (smooth[j]-smooth[j-3]) + .5*(smooth[j+1]-smooth[j-2])
          const support = Math.exp(edge/57 - .5*(d/3.3)**2 - .5*((u-pitch)/2.8)**2)
          center += support*d
          mass += support
        }
      }
    }
    return [nn-ff, -2*nf, center, mass]
  }
}

// Coordinates are relative to the shortest known column, and can be
// negative inside the measured band. Store the last four measured rows
// as initial conditions so the first direction is robust to small edits.
function* propagate(sample, columns, count) {
  const size = columns.length
  const shared = Math.min(...columns.map(c => c.length))
  const rim = columns.map(c => c.length - shared)
  const T = [], last = Math.max(...rim) + count + 4
  const given = (r, i) => columns[i][shared-5+r]
  for (let r = 0; r <= 4; r++) T.push(columns.map((c,i) => given(r,i)))
  const read = sectionReader(sample)
  const wDir = gaussian(1.55), wEdge = gaussian(6), wEvidence = gaussian(16/pitch)
  const axis = unit(sub(T[4][size-1], T[4][0]))
  let direction = along(T[4].map((p,i) => unit(sub(p,T[1][i]))), gaussian(1.05)).map(unit)

  for (let r = 5; r <= last; r++) {
    const row = T[r-1]
    // 27 voxels along the normal, ten along the tangent, and the interpolation halo.
    yield {points:row, radius:34}
    const across = row.map((p,i) =>
      unit(sub(row[Math.min(i+2,size-1)], row[Math.max(i-2,0)])))
    // Limit rotation of the transverse axis. Even very similar local
    // turns can otherwise stretch the marching strip across two sheets.
    const edge = along(across, wEdge).map(v =>
      unit(add(v.map(z => z*(1-.32)), axis, .32)))
    const v = direction.map((d,i) => unit(add(d,edge[i],-dot(d,edge[i]))))
    const n = v.map((d,i) => unit(cross(edge[i],d)))
    const evidence = along(row.map((p,i) => read(p,v[i],n[i])), wEvidence)
    const locked = i => r <= rim[i]+4
    let next = row.map((p,i) => {
      if (locked(i)) return given(r,i)
      const [a,b,center,mass] = evidence[i]
      const theta = .5*Math.atan2(b,a+.03)
      const ridge = Math.atan2(center/Math.max(.5,mass),pitch)
      const angle = .68*clip(theta+.30*clip(ridge-theta,.3),.53)
      const d = add(v[i].map(u => u*Math.cos(angle)), n[i], Math.sin(angle))
      return add(p,d,pitch)
    })

    // Start by restoring exact forward pitch. Then let the arc length
    // move slightly to avoid shear and bunching at tight folds.
    for (let pass = 0; pass <= 4; pass++) {
      next = next.map((p,i) => {
        if (locked(i)) return p
        let offset = [0,0,0]
        for (const j of [i-1,i+1]) {
          if (j < 0 || j >= size) continue
          const d = sub(next[j],p)
          const strain = 1 - pitch/Math.max(.1,norm(d))
          offset = add(offset,d,pass ? .26*clip(strain,.55) : .25*clip(strain,.5))
          if (pass) {
            const error = dot(d,edge[i]) - (j-i)*pitch
            offset = add(offset,edge[i],.6*error*.20)
          }
        }
        if (i > 0 && i < size-1) {
          const bend = add(sub(next[i-1],p),sub(next[i+1],p))
          offset = add(offset,n[i],(pass ? .10 : .13)*dot(bend,n[i]))
        }
        const move = sub(add(p,offset),row[i])
        const extra = pass ? clip(norm(move)-pitch,.85)*.62 : 0
        return add(row[i],unit(move),pitch+extra)
      })
    }
    T.push(next)
    direction = along(next.map((p,i) => {
      if (locked(i)) return unit(sub(p,T[r-2][i]))
      const velocity = unit(sub(p,row[i]))
      return unit(add(v[i].map(x => x*(1-.65)), velocity, .65))
    }), wDir).map(unit)
  }
  return {T, size, last, rim: rim.map(v => v+4), count}
}

// The correction stage uses a single scalar offset per vertex. Crossing
// normals at a crease can invalidate that model. Sample a full stack on
// each side of the front and constrain the motion to at most seven voxels.
const depth = 56, profileSize = 2*depth+1

function profiles(sample, {T, size, last, rim, count, lengths, starts}) {
  const N = size*last
  const free = new Uint8Array(N), valid = new Uint8Array(N)
  const points = new Array(N), normals = new Array(N)
  const raw = new Float32Array(N*profileSize)
  const signal = new Float32Array(raw.length)
  const integral = new Float64Array(profileSize+1)
  const at = (r,i) => T[Math.max(1,Math.min(last,r))][Math.max(0,Math.min(size-1,i))]

  for (let j = 0; j < N; j++) {
    const i = j%size, r = 1+Math.floor(j/size)
    if (r < (starts ? starts[i] : rim[i]-5) || r > rim[i]+(lengths ? lengths[i] : count)) continue
    valid[j] = 1
    free[j] = Number(r > rim[i])
    let dx = [0,0,0], dy = [0,0,0]
    for (let k = -2; k <= 2; k++) {
      const w = Math.exp(-.5*(k/1.2)**2)
      dx = add(dx, sub(at(r+k,i+2),at(r+k,i-2)), w)
      dy = add(dy, sub(at(r+2,i+k),at(r-2,i+k)), w)
    }
    const p = points[j] = T[r][i]
    const n = normals[j] = unit(cross(dx,dy))
    const offset = j*profileSize
    for (let i = 0; i < profileSize; i++) {
      const d = i-depth
      raw[offset+i] = sample(p[0]+d*n[0],p[1]+d*n[1],p[2]+d*n[2])
      integral[i+1] = integral[i]+raw[offset+i]
    }
    // Subtract the local baseline, then saturate isolated strong gradients.
    for (let i = 0; i < profileSize; i++) {
      const a = Math.max(0,i-8), b = Math.min(profileSize,i+9)
      const prev = offset+Math.max(0,i-1), next = offset+Math.min(profileSize-1,i+1)
      const v = .5*raw[offset+i]+.25*(raw[prev]+raw[next]) -
                (integral[b]-integral[a])/(b-a)
      signal[offset+i] = 55*Math.tanh(v/55)
    }
  }

  const edges = [], bends = [], active = []
  for (let a = 0; a < N; a++) {
    if (!valid[a]) continue
    if (free[a]) active.push(a)
    for (const step of [1,size]) {
      if (step === 1 && a%size === size-1) continue
      const b = a+step
      if (!valid[b] || (!free[a] && !free[b])) continue
      const n = unit(add(normals[a],normals[b]))
      const travel = sub(points[b],points[a])
      edges.push({a,b,length:norm(travel),offset:-dot(travel,n)})
      const c = b+step
      if (valid[c] && (step > 1 || b%size < size-1)) {
        let residual = 0
        for (let k = 0; k < 3; k++) {
          residual += (points[a][k]-2*points[b][k]+points[c][k])*normals[b][k]
        }
        bends.push({a,b,c,offset:-.25*clip(residual,1.5)})
      }
    }
  }
  return {N, size, active, raw, signal, points, normals, edges, bends}
}

// A local appearance term. A likely recto has brighter material on
// one side and a trough on the other. The sign matters. These intensity
// constants are for the unscaled uint8 scans in the examples.
function appearance({N, active, raw}) {
  const prior = new Float32Array(N*25)
  for (const j of active) {
    for (let k = -12; k <= 12; k++) {
      const c = j*profileSize+depth+k
      const top = .25*(raw[c]+raw[c+1]+raw[c+2]+raw[c+3])
      const gap = .25*(raw[c-6]+raw[c-5]+raw[c-4]+raw[c-3])
      const dark = Math.max(0,119-.6*top-.4*raw[c])
      let s = .85*Math.tanh((top-gap)/55) - .8*Math.min(4,(dark/32)**2) -
              .18*Math.min(3,((top-132)/21)**2)
      s += .23*Math.tanh((raw[c+1]-raw[c-2])/33)
      prior[j*25+12+k] = s
    }
  }
  return prior
}

function attract({active}, prior, h, rhs, diag) {
  for (const j of active) {
    let mass = 0, mean = 0, second = 0
    for (let k = -12; k <= 12; k++) {
      const w = Math.exp(-.5*((k-h[j])/2.55)**2 + 1.95*prior[j*25+12+k])
      mass += w
      mean += w*k
      second += w*k*k
    }
    if (mass <= 1e-6) continue
    mean /= mass
    const variance = second/mass - mean*mean
    const w = .12*Math.max(.2,Math.min(1.45,1.3-.58*variance/2.55**2))
    diag[j] += w
    rhs[j] += w*mean
  }
}

// Match a neighbor's profile within four voxels of the offset predicted
// by the local normal. Estimate fractional shifts from the top of the peak.
function matchProfiles({edges, signal}, h, radius, broad) {
  const size = 2*radius+1
  const weights = Float64Array.from({length:size}, (_,i) =>
    Math.exp(-.67*((i-radius)/radius)**2))
  const scores = new Float64Array(9)
  const shifts = new Float64Array(edges.length)
  const confidence = new Float64Array(edges.length)
  for (let e = 0; e < edges.length; e++) {
    const {a,b,length,offset} = edges[e]
    const g = Math.round(clip(offset,12))
    const lower = radius+4+Math.max(0,-g)
    const upper = profileSize-1-radius-4-Math.max(0,g)
    const center = Math.max(lower,Math.min(upper,Math.round(depth+.5*(h[a]+h[b]-g))))
    const i = a*profileSize+center-radius, j = b*profileSize+center-radius+g
    let x = 0, xx = 0, mass = 0
    for (let k = 0; k < size; k++) {
      const s = signal[i+k], w = weights[k]
      mass += w
      x += w*s
      xx += w*s*s
    }
    const den = Math.max(4,xx-x*x/mass)
    let best = 0
    for (let m = -4; m <= 4; m++) {
      let y = 0, yy = 0, xy = 0
      for (let k = 0; k < size; k++) {
        const s = signal[j+m+k], w = weights[k]
        y += w*s
        yy += w*s*s
        xy += w*s*signal[i+k]
      }
      const corr = (xy-x*y/mass)/Math.sqrt((den+mass*2)*Math.max(4,yy-y*y/mass+mass*2))
      scores[m+4] = corr-.0025*m*m
      if (scores[m+4] > scores[best]) best = m+4
    }
    const mid = scores[best], left = scores[Math.max(0,best-1)]
    const right = scores[Math.min(8,best+1)]
    const border = best === 0 || best === 8
    const subpixel = border ? 0 : clip(.5*(right-left)/Math.max(1e-6,2*mid-left-right),.5)
    let alt = -1
    for (let k = 0; k < scores.length; k++) {
      if (Math.abs(k-best)>2) alt = Math.max(alt,scores[k])
    }
    const peak = mid+.0025*(best-4)**2
    const sharp = .5+.5*Math.min(1,Math.max(0,(mid-alt)/.24))
    const w = .006 + Math.max(0,peak)**2.3*sharp*(border ? .25 : 1)*Math.min(1,5.3/(length+.0001))
    shifts[e] = g+best-4+subpixel
    confidence[e] = w
    if (broad) {
      // Keep a contribution from neighboring material at the finer scales.
      const v = .30*broad.confidence[e]
      shifts[e] = (shifts[e]*w+broad.shifts[e]*v)/(w+v)
      confidence[e] = w+v
    }
  }
  return {shifts, confidence}
}

// Anchor the offsets at the supplied vertices. Solve for a single height
// per movable vertex so shifts along rows and columns agree even around
// closed loops. The bending penalty acts on consecutive triples.
function integrate(field, h, match, prior) {
  const {N, active, edges, bends} = field
  const {shifts, confidence} = match
  const rhs = new Float64Array(N), diag = new Float64Array(N).fill(prior ? .002 : .0006)
  const denom = new Float64Array(N)
  const bend = prior ? .19 : .20
  if (prior) attract(field,prior,h,rhs,diag)
  for (let e = 0; e < edges.length; e++) {
    const {a,b} = edges[e], w = confidence[e]
    denom[a] += w
    denom[b] += w
    rhs[b] += w*shifts[e]
    rhs[a] -= w*shifts[e]
  }
  for (const {a,b,c,offset} of bends) {
    denom[a] += bend
    denom[b] += 4*bend
    denom[c] += bend
    const u = bend*offset
    rhs[a] += u
    rhs[b] -= 2*u
    rhs[c] += u
  }

  function multiply(v, y) {
    for (let i = 0; i < N; i++) y[i] = diag[i]*v[i]
    for (let e = 0; e < edges.length; e++) {
      const {a,b} = edges[e]
      const t = (v[b]-v[a])*confidence[e]
      y[a] -= t
      y[b] += t
    }
    for (const {a,b,c} of bends) {
      const t = bend*(v[a]-2*v[b]+v[c])
      y[a] += t
      y[b] -= 2*t
      y[c] += t
    }
  }

  // Jacobi-preconditioned conjugate gradients. Entries outside active
  // remain zero in both h and p, including all measured positions.
  const x = new Float64Array(N), r = new Float64Array(N)
  const z = new Float64Array(N), p = new Float64Array(N)
  multiply(h,x)
  let rz = 0
  for (const i of active) {
    denom[i] += diag[i]
    r[i] = rhs[i]-x[i]
    p[i] = z[i] = r[i]/denom[i]
    rz += r[i]*z[i]
  }
  for (let k = 0; k < 110 && rz > 1e-8; k++) {
    multiply(p,x)
    let energy = 0
    for (const i of active) energy += x[i]*p[i]
    if (energy < 1e-14) break
    const alpha = rz/energy
    let next = 0
    for (const i of active) {
      h[i] += alpha*p[i]
      r[i] -= alpha*x[i]
      z[i] = r[i]/denom[i]
      next += r[i]*z[i]
    }
    const beta = next/rz
    rz = next
    for (const i of active) p[i] = z[i]+beta*p[i]
  }
  for (const i of active) h[i] = clip(h[i],prior ? 7 : 10)
}

function* stages(sample, columns, count) {
  if (!Array.isArray(columns) || columns.length < 5 || columns.length > 1024 ||
      !Number.isInteger(count) || count < 1 || count > 512) {
    throw new Error("Expected 5 to 1024 columns and 1 to 512 new rows")
  }
  for (const column of columns) {
    if (!Array.isArray(column) || column.length < 5 || column.length > 2048) {
      throw new Error("Each column must have at least five consecutive measured points")
    }
    for (const q of column) {
      if (!Array.isArray(q) || q.length !== 3 || !q.every(x => Number.isFinite(x) && x >= 0)) {
        throw new Error("Expected finite native XYZ landmarks")
      }
    }
  }
  const lengths = columns.map(c => c.length)
  if ((count+Math.max(...lengths)-Math.min(...lengths)+4)*columns.length > 150000) {
    throw new Error("Split the proposed strip into shorter or narrower sections")
  }
  const front = yield* propagate(sample,columns,count)
  // Read only blocks near the proposed sheet, including the final profile halo.
  for (let r = 1; r <= front.last; r += 16) {
    const points = []
    for (let t = r; t < Math.min(r+16,front.last+1); t++) {
      for (let i = 0; i < front.size; i++) {
        const d = t-front.rim[i]
        if (d >= -5 && d <= count) points.push(front.T[t][i])
      }
    }
    yield {points,radius:60}
  }
  const field = profiles(sample,front)
  const h = new Float64Array(field.N)
  const prior = appearance(field)
  let broad
  for (const radius of [19,10,8]) {
    const match = matchProfiles(field,h,radius,broad)
    if (!broad) broad = match
    integrate(field,h,match,prior)
  }
  // Provide the uncorrected surface as a separate review option.
  const draft = [], corrected = []
  for (let i = 0; i < columns.length; i++) {
    const a = [], b = []
    for (let k = 1; k <= count; k++) {
      const row = front.rim[i]+k, j = (row-1)*front.size+i
      const x = front.T[row][i]
      const y = add(x,field.normals[j],h[j])
      if (![...x,...y].every(Number.isFinite)) throw new Error("Invalid surface")
      a.push(x)
      b.push(y)
    }
    draft.push(a)
    corrected.push(b)
  }
  return {draft,corrected}
}

function grow(sample, columns, count) {
  const flow = stages(sample,columns,count)
  let step = flow.next()
  while (!step.done) step = flow.next()
  return step.value
}

// The numerical method is identical for a preloaded crop and a chunked
// store. Only I/O between successive updates can be asynchronous.
async function growTiled(store, columns, count) {
  const flow = stages(store.sample,columns,count)
  let step = flow.next()
  while (!step.done) {
    const {points,radius} = step.value
    await store.prepare(points,radius)
    step = flow.next()
  }
  return step.value
}

// Refit an existing continuation, keeping the approved band pinned.
// An absolute dark-to-bright term can pull an already traced surface to
// a neighboring winding. Use relative shifts only. Weak screening keeps
// the low-frequency error bounded as distance from the anchors grows.
async function refit(store, columns, continuation, calibrate = false) {
  const size = columns.length, count = continuation[0]?.length
  if (size < 5 || size > 1024 || continuation.length !== size ||
      !Number.isInteger(count) || count < 1 || count > 512 ||
      continuation.some(c => c.length !== count)) {
    throw new Error("Expected one equal-length continuation per measured column")
  }
  const known = Math.min(...columns.map(c => c.length))
  const depth = Math.min(known,6)
  const rim = columns.map(c => c.length-known+depth)
  const last = Math.max(...rim)+count
  if (depth < 5 || size*last > 150000) throw new Error("Check the measured band or split the patch")
  const T = [null]
  for (let r = 1; r <= last; r++) {
    // At a ragged outer boundary pad the derivative stencil by clamping
    // to the last available point. Only real cells enter the solve.
    const row = rim.map((edge,i) => r <= edge
      ? columns[i][known-depth+r-1]
      : continuation[i][Math.min(count,r-edge)-1])
    if (row.some(p => !p || p.length !== 3 || !p.every(x => Number.isFinite(x) && x > 0))) {
      throw new Error("Missing or invalid XYZ in the approved band or continuation")
    }
    T.push(row)
  }
  return fitRegion(store,{T,size,last,rim,count},calibrate)
}

// The native adapter also supplies per-line lengths for partial walks.
// T contains clamped samples for derivatives beyond the edge. Only the
// approved band and actual proposed cells take part in the solve.
async function fitRegion(store,front,calibrate) {
  const {T,size,last,rim,count,lengths} = front
  for (let r = 1; r <= last; r += 16) {
    await store.prepare(T.slice(r,r+16).flat(),60)
  }
  const field = profiles(store.sample,front)
  const h = new Float64Array(field.N)
  let broad
  for (const radius of [19,10,8]) {
    const match = matchProfiles(field,h,radius,broad)
    if (!broad) broad = match
    integrate(field,h,match,null)
  }
  const heights = calibrate
    ? await require("./calibrate.cjs").calibrate(store.native(),front,h,calibrate === "carry")
    : h
  const result = []
  for (let i = 0; i < size; i++) {
    const line = []
    for (let k = 1; k <= (lengths ? lengths[i] : count); k++) {
      const row = rim[i]+k, j = (row-1)*size+i
      line.push(add(T[row][i],field.normals[j],heights[j]))
    }
    result.push(line)
  }
  return result
}

module.exports = {sampler, grow, growTiled, refit, fitRegion}
