// Narrow in-memory implementation for the shared native TIFF adapters.
// Inputs are File objects selected with the local directory picker.
"use strict"

const source=new Map(),output=new Map()
async function attach(root,list) {
  const seen=new Set()
  for (const f of list) {
    const parts=(f.webkitRelativePath || f.name).split("/")
    if (parts.length>2) continue
    const name=parts.at(-1)
    if (name!=="meta.json" && !/\.tiff?$/i.test(name)) continue
    if (!name || name!==f.name || seen.has(name.toLowerCase()) ||
        /[\\/:<>|?*\x00-\x1f]/.test(name)) throw new Error("Ambiguous TIFF filename")
    if (f.size>512*1024*1024 || (name==="meta.json" && f.size>4*1024*1024)) {
      throw new Error("Use a smaller patch for browser review")
    }
    source.set(root+"/"+name,f)
    seen.add(name.toLowerCase())
  }
  for (const n of ["x.tif","y.tif","z.tif","meta.json"]) {
    if (!source.has(root+"/"+n)) throw new Error("Select the "+root+" folder containing "+n)
  }
}

async function readdir(dir) {
  const paths=[...source.keys(),...output.keys()].filter(k=>k.startsWith(dir+"/"))
  return paths.map(k=>({name:k.slice(dir.length+1),isFile:()=>true}))
}
async function readFile(file,encoding) {
  let data=output.get(file)
  if (!data) {
    if (!source.has(file)) throw new Error("Missing file "+file)
    data=new Uint8Array(await source.get(file).arrayBuffer())
  }
  return encoding ? new TextDecoder().decode(data) : data
}
async function writeFile(file,data) {
  if (output.has(file)) throw new Error("Duplicate output "+file)
  output.set(file,typeof data==="string" ? new TextEncoder().encode(data) : data)
}
async function copyFile(file,to) {
  return writeFile(to,await readFile(file))
}
async function outputs() {
  const out=new Map()
  for (const [k,v] of output) if (k==="result.json" || k.startsWith("review.tifxyz/")) out.set(k,v)
  return out
}

module.exports={attach,readdir,readFile,writeFile,copyFile,mkdir:async()=>{},outputs}
