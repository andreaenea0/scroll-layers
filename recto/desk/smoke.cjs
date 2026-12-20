"use strict"
const { chromium } = require("playwright")
const path=require("node:path")
const {pathToFileURL}=require("node:url")
const assert=require("node:assert/strict")
const [folder,demo,output]=process.argv.slice(2)
async function check(browser) {
  const page=await browser.newPage({acceptDownloads:true,viewport:{width:1360,height:840}})
  const failures=[], network=[]
  page.on("pageerror",err=>failures.push(err.message))
  page.on("request",r=>{
    if(r.url().startsWith("http")){
      network.push(r.url())
      if(r.method()!=="GET"||!/^https:\/\/vesuvius-challenge-open-data\.s3\.us-east-1\.amazonaws\.com\/PHerc0139\/volumes\/[\w.-]+\.zarr\/0\/(\.zarray|\d+\/\d+\/\d+)$/.test(r.url())) failures.push("unexpected request")
    }
  })
  page.on("console",c=>{if(c.type()==="error") console.log("browser",c.text().slice(0,200))})
  page.setDefaultTimeout(45000)
  // Use an isolated clipboard sink for this test only.
  await page.addInitScript(()=>{
    Object.defineProperty(navigator,"clipboard",{value:{writeText:async value=>{window.testCopied=value}}})
  })
  await page.goto(pathToFileURL(path.resolve(folder,"Scroll-Layers.html")).href)
  assert.equal(await page.locator("#scan option").count(),7)
  assert.equal(await page.evaluate(()=>[...document.images].filter(im=>im.naturalWidth>0).length),4)
  assert.equal(network.length,0)
  let firstHash
  async function fit() {
    await page.click("#start")
    await page.waitForSelector("#output:visible,#error:visible")
    if(await page.isVisible("#error")) throw Error(await page.textContent("#error"))
    if (!firstHash) firstHash=await page.textContent("#hash")
    assert.match(firstHash,/^[a-f0-9]{64}$/)
    assert.equal(await page.textContent("#hash"),firstHash)
    assert.equal(await page.locator("#site option").count(),8)
    await waitForSlice("Z")
    console.log("approved",await page.textContent("#fixed"),"adjusted",await page.textContent("#count"),"digest",await page.textContent("#hash"))
  }
  async function waitForSlice(axis){
    await page.waitForFunction(a=>document.getElementById("sliceText").textContent.startsWith(a+" = "),axis)
    return Number((await page.textContent("#sliceText")).match(/\d+/)[0])
  }
  await fit()
  assert.match(await page.textContent("#fitSummary"),/Demo verified/)
  const z=await waitForSlice("Z")
  const survey=[]
  async function checkView(plane,where) {
    const axis={XY:"Z",XZ:"Y",YZ:"X"}[plane]
    const level=await waitForSlice(axis)
    const actual=await page.evaluate(()=>{
      const pos={XY:[0,1,2],XZ:[0,2,1],YZ:[1,2,0]}[current.plane]
      const target=[]
      target[pos[0]]=current.x0+current.width/2
      target[pos[1]]=current.y0+current.height/2
      target[pos[2]]=current.level
      return {target,voxel:current.raw[(current.height/2)*current.width+current.width/2]}
    })
    await page.click("#copy")
    const copied=await page.evaluate(()=>window.testCopied.split(", ").map(Number))
    const result={plane,level,display:actual.target,clipboard:copied,intended:where,raw:actual.voxel}
    survey.push(result)
    return result
  }
  const base=(await page.textContent("#focus")).split(", ").map(Number)
  const add=(...d)=>d.map((v,i)=>v+base[i])
  await checkView("XY",base)
  await page.click("#next")
  await checkView("XY",add(0,0,1))
  await page.selectOption("#plane","XZ")
  await checkView("XZ",add(0,0,1))
  await page.click("#back")
  await checkView("XZ",add(0,-1,1))
  await page.selectOption("#plane","YZ")
  await checkView("YZ",add(0,-1,1))
  await page.click("#next")
  await checkView("YZ",add(1,-1,1))
  await page.selectOption("#plane","XY")
  await checkView("XY",add(1,-1,1))
  await page.selectOption("#plane","XZ")
  await checkView("XZ",add(1,-1,1))
  await page.click("#center")
  await checkView("XZ",base)
  await page.selectOption("#plane","XY")
  await checkView("XY",base)
  console.log("center checks",survey.length)
  for(const entry of survey) {
    assert.deepEqual(entry.display,entry.intended)
    assert.deepEqual(entry.clipboard,entry.intended)
  }
  for(const [a,b] of [[0,8],[0,9],[1,2],[3,4],[5,6],[5,7]]) assert.equal(survey[a].raw,survey[b].raw)
  const blocked=await page.evaluate(()=>{
    document.getElementById("next").click()
    return document.getElementById("copy").disabled
  })
  assert.equal(blocked,true)
  await waitForSlice("Z")
  await page.click("#center")
  await waitForSlice("Z")
  const distinct=()=>page.evaluate(()=>{
    const x=id=>document.getElementById(id).getContext("2d").getImageData(0,0,720,432).data
    const a=x("original"),b=x("revised")
    return a.some((v,i)=>v!==b[i])
  })
  assert(await distinct())
  await page.uncheck("#overlay")
  assert.equal(await distinct(),false)
  await page.check("#overlay")
  await page.click("#next")
  assert.equal(await waitForSlice("Z"),z+1)
  await page.click("#center")
  assert.equal(await waitForSlice("Z"),z)
  await page.selectOption("#plane","XZ")
  const y=await waitForSlice("Y")
  await page.selectOption("#site","1")
  await waitForSlice("Y")
  await page.selectOption("#plane","YZ")
  const x=await waitForSlice("X")
  console.log("slices",z,y,x,"CT requests",network.length)
  await page.click("#own")
  await page.click("#start")
  assert(await page.isVisible("#error"))
  await page.selectOption("#scan","139")
  await page.selectOption("#method","calibrate")
  await page.setInputFiles("#first",path.resolve(demo,"approved.tifxyz"))
  await page.setInputFiles("#second",path.resolve(demo,"growpatch.tifxyz"))
  await fit()
  const [download]=await Promise.all([page.waitForEvent("download"),page.click("#save")])
  await download.saveAs(output)
  await page.click("#sample")
  await page.click("#start")
  await page.click("#cancel")
  assert(await page.isVisible("#start"))
  assert.equal(await page.isVisible("#output"),false)
  for(const width of [1360,1024,790,390]){
    await page.setViewportSize({width,height:800})
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),"width "+width)
  }
  assert.deepEqual(failures,[])
  console.log("passed demo, overlays, local inputs, export, cancel and layout")
}
async function main(){
  const browser=await chromium.launch()
  try { console.log("Chrome",browser.version());await check(browser) }
  finally {await browser.close()}
}
main().catch(e=>{console.error(e.message);process.exitCode=1})
