// Stream the public level-zero uint8 CT as a lattice of sampled blocks.
// The numerical solver only sees continuous voxel coordinates and raw
// intensities. It has no access to the rest of a reference surface.
"use strict"

function makeGrid(shapeZYX, stride, getBlock) {
  if (!Array.isArray(shapeZYX) || shapeZYX.length !== 3 ||
      !shapeZYX.every(v => Number.isSafeInteger(v) && v > 1 && v <= 100000) ||
      !Array.isArray(stride) || stride.length !== 3 ||
      !stride.every(v => v === 1 || v === 2 || v === 4)) throw new Error("Check CT layout")
  const [dz,dy,dx] = shapeZYX
  const [sx,sy,sz] = stride
  const nx = Math.ceil(dx/sx), ny = Math.ceil(dy/sy), nz = Math.ceil(dz/sz)
  const bx = 128/sx, by = 128/sy, bz = 128/sz
  const mx = Math.ceil(dx/128), my = Math.ceil(dy/128), mz = Math.ceil(dz/128)
  const key = (x,y,z) => (z*my+y)*mx+x
  const blocks = new Map()
  const full = sx === 1 && sy === 1 && sz === 1
  let previous = -1, data
  let requests = 0, outside = 0

  function at(i,j,k) {
    const id = key((i/bx)|0,(j/by)|0,(k/bz)|0)
    if (previous !== id) {
      data = blocks.get(id)
      if (!data) throw new Error("Missing CT block in the requested neighborhood")
      previous = id
    }
    return data[((k%bz)*by+(j%by))*bx+(i%bx)]
  }

  function sample(x,y,z) {
    x /= sx
    y /= sy
    z /= sz
    requests++
    if (x < 0 || y < 0 || z < 0 || x >= nx-1 || y >= ny-1 || z >= nz-1) {
      outside++
      return 0
    }
    const i = x|0, j = y|0, k = z|0
    const a = x-i, b = y-j, c = z-k
    return (1-a) * ((1-c)*((1-b)*at(i,j,k) + b*at(i,j+1,k)) +
                        c*((1-b)*at(i,j,k+1) + b*at(i,j+1,k+1))) +
              a * ((1-c)*((1-b)*at(i+1,j,k) + b*at(i+1,j+1,k)) +
                        c*((1-b)*at(i+1,j,k+1) + b*at(i+1,j+1,k+1)))
  }

  async function prepare(points, radius) {
    const needed = new Map(), keep = full ? new Set() : null
    for (const [x,y,z] of points) {
      const first = t => Math.max(0, Math.floor((t-radius)/128))
      const last = (t,n) => Math.min(n-1, Math.floor((t+radius)/128))
      for (let k = first(z); k <= last(z,mz); k++) {
        for (let j = first(y); j <= last(y,my); j++) {
          for (let i = first(x); i <= last(x,mx); i++) {
            const id = key(i,j,k)
            if (keep) keep.add(id)
            if (!blocks.has(id)) needed.set(id,[i,j,k])
          }
        }
      }
    }
    // The full-resolution calibration consumes a short strip at a time.
    // Drop old native blocks before loading the next strip.
    if (keep) {
      previous = -1
      data = undefined
      for (const id of blocks.keys()) if (!keep.has(id)) blocks.delete(id)
    }
    const queue = Array.from(needed)
    async function read() {
      while (queue.length) {
        const [id, tile] = queue.pop()
        const raw = await getBlock(tile)
        if (!(raw instanceof Uint8Array) || raw.length !== 128**3) {
          throw new Error("Expected an uncompressed 128 x 128 x 128 public CT block")
        }
        if (full) {
          blocks.set(id,raw)
          continue
        }
        const out = new Uint8Array(bx*by*bz)
        let p = 0
        for (let k = 0; k < 128; k += sz) {
          for (let j = 0; j < 128; j += sy) {
            const offset = (k*128+j)*128
            for (let i = 0; i < 128; i += sx) out[p++] = raw[offset+i]
          }
        }
        blocks.set(id,out)
      }
    }
    await Promise.all(Array.from({length:Math.min(4,queue.length)}, read))
  }
  return {sample, prepare, stats:() => ({requests, outside, blocks:blocks.size})}
}

module.exports = {makeGrid}
