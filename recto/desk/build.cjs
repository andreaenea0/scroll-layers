// Produce one static HTML file and its download ZIP. No build dependencies.
"use strict"
const fs=require("node:fs")
const path=require("node:path")
const {archive}=require("./zip.cjs")

function part(text,start,stop) {
  const i=text.indexOf(start), j=text.indexOf(stop,i)
  if (i<0 || j<=i) throw new Error("Check shared code at "+start)
  return text.slice(i,j)
}

function build(source) {
  const scripts={}
  for (const name of ["changes","solver","calibrate","grid","tiff"]) {
    scripts["./"+name+".cjs"]=source(name+".cjs")
  }
  scripts["./zip.cjs"]=source("desk/zip.cjs")
  scripts["node:fs/promises"]=source("desk/files.cjs")
  scripts["./adapters.cjs"]=[
    '"use strict"',
    'const fs=require("node:fs/promises")',
    'const path={join:(...parts)=>parts.join("/")}',
    'const randomUUID=()=>crypto.randomUUID()',
    'const {emptyChannel,decodeChannel,decodeMask}=require("./tiff.cjs")',
    part(source("revise.cjs"),"function maskAt","async function main"),
    'module.exports={read,write}'
  ].join("\n")
  scripts["./layout.cjs"]=part(source("example.cjs"),"function checkLayout","async function volume")+
    'module.exports={checkLayout}'
  const hashes=JSON.parse(part(source("demo.cjs"),"const expected = [","function unpack").split("=")[1])
  const inputs={scans:JSON.parse(source("scans.json")),fixture:{hashes,csv:source("fixtures/w058.csv")}}
  scripts["./inputs.json"]="module.exports="+JSON.stringify(inputs)
  scripts["./check.cjs"]=part(source("desk/check.cjs"),"function numbers","if (require.main")+
    'module.exports={fingerprint}'
  scripts["./check.json"]="module.exports="+JSON.stringify(JSON.parse(source("desk/check.json")))
  scripts["./worker.js"]=source("desk/worker.js")
  const worker=[
    '"use strict"',
    'const factories=Object.create(null),loaded=Object.create(null)',
    'function require(key){',
    '  if(!factories[key]) throw new Error("Unknown module "+key)',
    '  if(!loaded[key]) {',
    '    const target=loaded[key]={exports:{}}',
    '    factories[key](target,require)',
    '  }',
    '  return loaded[key].exports',
    '}',
    ...Object.entries(scripts).map(([name,text])=>
      "factories["+JSON.stringify(name)+"]=function(module,require){\n"+text+"\n}"),
    'require("./worker.js")'
  ].join("\n")
  let page=source("desk/page.html").replace("/*SCANS*/",()=>JSON.stringify(inputs.scans))
  for (const k of ["surface","xy"]) for (let i=1;i<=2;i++) {
    const data=source("../evidence/refit-w058-40-"+k+"-"+i+".png")
    page=page.replace("@"+k.toUpperCase()+i+"@",()=>"data:image/png;base64,"+data)
  }
  if (/<\/script/i.test(worker) || page.split("/*WORKER*/").length!==2) throw new Error("Invalid worker boundary")
  return page.replace("/*WORKER*/",()=>worker)
}

function packagePage(page,license) {
  const utf=new TextEncoder()
  return archive(new Map([["Scroll-Layers.html",utf.encode(page)],["LICENSE.txt",utf.encode(license)]]))
}

if (require.main===module) {
  const source=f=>fs.readFileSync(path.resolve(__dirname,"..",f),f.endsWith(".png")?"base64":"utf8")
  const page=build(source)
  const out=process.argv[2]
  if (!out) throw new Error("Usage: node recto/desk/build.cjs NEW_DIRECTORY")
  fs.mkdirSync(out)
  fs.writeFileSync(path.join(out,"Scroll-Layers.html"),page,{flag:"wx"})
  fs.writeFileSync(path.join(out,"Scroll-Layers.zip"),Buffer.concat(packagePage(page,source("../LICENSE"))),{flag:"wx"})
}
module.exports={build,packagePage}
