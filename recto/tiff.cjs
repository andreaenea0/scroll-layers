// A deliberately small adapter for single-channel, uncompressed,
// little-endian float32 coordinate or 8-bit validity TIFFs.
"use strict"

function decode(raw, mask) {
  const v = new DataView(raw.buffer,raw.byteOffset,raw.byteLength)
  const u16 = i => v.getUint16(i,true)
  const u32 = i => v.getUint32(i,true)
  if (u16(0) !== 0x4949 || u16(2) !== 42) throw new Error("Expected classic little-endian TIFF")
  const dir = u32(4), n = u16(dir), tags = new Map()
  if (u32(dir+2+12*n)) throw new Error("Multiple images in a coordinate channel")
  for (let i = 0; i < n; i++) {
    const p = dir+2+12*i, type = u16(p+2)
    if (type !== 3 && type !== 4) continue
    const count = u32(p+4), size = type === 3 ? 2 : 4
    if (count > 65536) throw new Error("Oversized TIFF field")
    const offset = count*size <= 4 ? p+8 : u32(p+8)
    const get = type === 3 ? u16 : u32
    tags.set(u16(p),Array.from({length:count},(_,j) => get(offset+size*j)))
  }
  const value = (tag,def) => tags.get(tag)?.[0] ?? def
  const w = value(256), h = value(257), r = value(278,h)
  const offsets = tags.get(273), sizes = tags.get(279)
  const bytes = mask ? 1 : 4
  if (!w || !h || !r || w*h > (mask ? 128e6 : 8e6) ||
      value(258) !== 8*bytes || value(339,1) !== (mask ? 1 : 3) ||
      (mask && value(262,1) !== 1) ||
      value(259,1) !== 1 || value(274,1) !== 1 || value(277,1) !== 1 ||
      value(317,1) !== 1 || offsets?.length !== Math.ceil(h/r) ||
      sizes?.length !== offsets.length) throw new Error("Expected uncompressed "+(mask ? "uint8" : "float32")+" strips")
  const data = mask ? new Uint8Array(w*h) : new Float32Array(w*h)
  for (let i = 0; i < offsets.length; i++) {
    const count = w*Math.min(r,h-i*r)
    if (sizes[i] !== bytes*count || offsets[i]+sizes[i] > v.byteLength) throw new Error("Wrong TIFF strip size")
    if (mask) data.set(new Uint8Array(v.buffer,v.byteOffset+offsets[i],count),i*r*w)
    else for (let j = 0; j < count; j++) data[i*r*w+j] = v.getFloat32(offsets[i]+4*j,true)
  }
  return {w,h,data}
}

function decodeChannel(raw) {
  return decode(raw,false)
}

function decodeMask(raw) {
  return decode(raw,true)
}

// The public example writer inserts little-endian values at byte 272.
function emptyChannel(w,h) {
  if (!Number.isInteger(w) || !Number.isInteger(h) || w < 1 || h < 1 || w*h > 8e6) {
    throw new Error("Split the input into smaller patches")
  }
  const bytes = 4*w*h, data = new Uint8Array(272+bytes)
  const view = new DataView(data.buffer)
  const u16 = (p,v) => view.setUint16(p,v,true)
  const u32 = (p,v) => view.setUint32(p,v,true)
  const fields = [
    [256,4,w],[257,4,h],[258,3,32],[259,3,1],[262,3,1],
    [273,4,272],[277,3,1],[278,4,h],[279,4,bytes],[339,3,3]
  ]
  u16(0,0x4949)
  u16(2,42)
  u32(4,8)
  u16(8,fields.length)
  fields.forEach(([tag,type,value],i) => {
    const p = 10+12*i
    u16(p,tag)
    u16(p+2,type)
    u32(p+4,1)
    u32(p+8,value)
  })
  return data
}

module.exports = {decodeChannel,decodeMask,emptyChannel}
