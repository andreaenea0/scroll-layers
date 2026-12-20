// Write a small, uncompressed ZIP32 in memory, without filesystem access.
"use strict"

const table = Uint32Array.from({length:256},(_,i) => {
  for (let b=0;b<8;b++) i = (i>>>1)^((i&1) ? 0xedb88320 : 0)
  return i
})

function crc32(bytes) {
  let n = 0xffffffff
  for (const x of bytes) n = table[(n^x)&255]^(n>>>8)
  return ~n>>>0
}

function archive(files) {
  const local = [], central = [], utf = new TextEncoder()
  let offset=0, size=0
  if (!(files instanceof Map) || !files.size || files.size>=65535) throw new Error("Check file count")
  for (const [path,bytes] of files) {
    if (!(bytes instanceof Uint8Array) || path.split("/").some(part =>
        !part || part==="." || part===".." || /[\\:\0-\x1f]/.test(part))) {
      throw new Error("Invalid archive entry")
    }
    const name=utf.encode(path), n=name.length
    if (n>65535 || bytes.length+offset+size+2*n+98>=0xffffffff) throw new Error("Archive too large")
    const first = new Uint8Array(30+n), second = new Uint8Array(46+n)
    const a=new DataView(first.buffer), b=new DataView(second.buffer)
    a.setUint32(0,0x04034b50,true)
    a.setUint16(4,20,true)
    a.setUint16(6,0x800,true)
    a.setUint16(12,33,true)
    a.setUint32(14,crc32(bytes),true)
    a.setUint32(18,bytes.length,true)
    a.setUint32(22,bytes.length,true)
    a.setUint16(26,n,true)
    first.set(name,30)
    b.setUint32(0,0x02014b50,true)
    b.setUint16(4,20,true)
    second.set(first.subarray(4,30),6)
    b.setUint32(42,offset,true)
    second.set(name,46)
    local.push(first,bytes)
    central.push(second)
    offset+=first.length+bytes.length
    size+=second.length
  }
  const tail=new Uint8Array(22), v=new DataView(tail.buffer)
  v.setUint32(0,0x06054b50,true)
  v.setUint16(8,files.size,true)
  v.setUint16(10,files.size,true)
  v.setUint32(12,size,true)
  v.setUint32(16,offset,true)
  return [...local,...central,tail]
}

module.exports={archive}
