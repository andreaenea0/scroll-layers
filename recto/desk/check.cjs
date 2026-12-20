// Check numerical agreement between JS engines without feeding a reference
// surface to the solver. Each output coordinate gets a one-bit rounding hint.
// The bit is the parity of its reference value rounded at 1/512 voxel.
// This chooses between two offset grids of step 1/256, keeping the reference
// at least 1/1024 voxel from a boundary. Matching the hash bounds component
// error by 3/1024 voxel, including the reference rounding.
"use strict"

function numbers(points) {
  if (points.length!==3*144*144) throw new Error("Wrong example dimensions")
  const out=[]
  for (let r=52;r<92;r++) for (let c=52;c<92;c++) {
    const j=3*(144*r+c)
    out.push(points[j],points[j+1],points[j+2])
  }
  return out
}

function fingerprint(points,hex) {
  const values=numbers(points)
  if (hex.length!==values.length/4 || !/^[0-9a-f]+$/.test(hex)) throw new Error("Bad example check")
  return Int32Array.from(values,(v,i)=>{
    const bit=(parseInt(hex[i>>2],16)>>(i%4))&1
    return 2*Math.round(v*256-bit/2)+bit
  })
}

if (require.main===module) {
  const fs=require("node:fs"),path=require("node:path")
  const {decodeChannel}=require("../tiff.cjs")
  const {digest}=require("../example.cjs")
  const root=process.argv[2]
  const points=new Float32Array(144*144*3)
  for (const [k,ch] of [..."xyz"].entries()) {
    const a=decodeChannel(fs.readFileSync(path.join(root,ch+".tif")))
    if (a.w!==144 || a.h!==144) throw new Error("Check example size")
    for (let j=0;j<a.data.length;j++) points[3*j+k]=a.data[j]
  }
  const bytes=a=>new Uint8Array(a.buffer,a.byteOffset,a.byteLength)
  if (digest(bytes(points))!=="a91d07091d79e5592cd84ab7998d40d9c40994716bf4de82b3398ac028ea791a") {
    throw new Error("Run the published CLI demo and pass its after/refined.tifxyz directory")
  }
  const bits=numbers(points).map(v=>Math.round(v*512)&1)
  let hex=""
  for (let j=0;j<bits.length;j+=4) hex+=(bits[j]+2*bits[j+1]+4*bits[j+2]+8*bits[j+3]).toString(16)
  console.log(JSON.stringify({hex,sha256:digest(bytes(fingerprint(points,hex)))},null,2))
}

module.exports={fingerprint}
