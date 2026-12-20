"""Local-only review UI. The data marker is replaced by validated CT measurements."""

HTML = r'''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src data:">
<title>PHerc. 211 · Scroll Layers</title>
<style>
:root{color-scheme:dark;--bg:#0d1419;--panel:#172127;--fg:#e9f1f3;--dim:#a6bbc4;--line:#34464e;--a:#ffbf69;--b:#67dcff;--ref:#cbff99}
*{box-sizing:border-box}body{margin:0 auto;background:var(--bg);color:var(--fg);max-width:1180px;padding:17px 24px 24px;font:15px/1.45 system-ui,sans-serif}
header,nav,.row,.actions,.slider{display:flex;align-items:center;gap:10px;flex-wrap:wrap}
header{padding-bottom:13px;border-bottom:1px solid var(--line);justify-content:space-between}
.mark{display:inline-flex;align-items:center;font-size:13px;font-weight:650;letter-spacing:.13em;color:#c0d2d8}
svg{margin-right:9px}h1{font-size:23px;margin:3px 0 0;font-weight:610;letter-spacing:-.02em}
button{color:inherit;background:var(--panel);border:1px solid var(--line);border-radius:6px;cursor:pointer;font:inherit;padding:7px 13px}
button:focus-visible,input:focus-visible{outline:2px solid white;outline-offset:3px}
button:hover{background:#26363d}button[aria-pressed=true]{background:#dcebed;border-color:#dcebed;color:#0d1419}
button:disabled{opacity:.55;cursor:default}
.small,footer{font-size:13px;color:var(--dim)}.num{font-family:ui-monospace,monospace;font-variant-numeric:tabular-nums}
nav button{font-weight:550;min-width:40px;padding:7px 10px}
nav button.done:after{content:" ✓";font-size:11px}
.top{justify-content:space-between;margin:13px 0 9px}.map{position:relative;line-height:0;cursor:crosshair}
.map img{width:100%;height:auto;max-height:210px}
#cursor{position:absolute;width:3.44%;height:13%;border:2px solid var(--a);box-shadow:0 0 0 1px #111,0 0 10px #000;transform:translate(-50%,-50%);pointer-events:none}
.grid{display:grid;grid-template-columns:1fr 1.16fr;gap:20px;margin-top:12px}
h2{font-size:15px;font-weight:600;letter-spacing:.01em;margin:0 0 7px}.thumbs{display:grid;grid-template-columns:1fr 1fr;gap:10px}
.thumb{padding:0;text-align:left;background:none;border:0;min-width:0}
.thumb img{width:100%;height:auto;display:block;margin-bottom:7px}
.thumb strong{font-size:14px}.thumb[aria-pressed=true]{background:none;color:inherit}
.thumb[aria-pressed=true] img{outline:2px solid currentColor;outline-offset:-2px}
.a,#aPanel[aria-pressed=true]{color:var(--a)}.b,#bPanel[aria-pressed=true]{color:var(--b)}
.r{color:var(--ref)}#xy{position:relative;width:100%;background:#000;line-height:0}
#slice{width:100%;display:block;image-rendering:pixelated}#overlay{position:absolute;width:100%;height:100%;top:0;left:0;pointer-events:none}
label{display:flex;align-items:center;gap:5px;cursor:pointer}input[type=checkbox]{accent-color:#cddde4;margin:0;cursor:pointer}
input[type=range]{accent-color:#d5e7ee;flex:1;min-width:90px;cursor:pointer}
.slider{gap:7px;padding-top:8px}.slider button{padding:0 9px;font-size:18px}.slider output{min-width:72px}
.over{margin:6px 0;gap:14px;font-size:14px}.actions{padding-top:13px;margin-top:14px;border-top:1px solid var(--line)}
#choice{display:flex;flex-wrap:wrap;gap:6px}#choice button{padding:5px 9px;font-size:14px}
#focusXYZ,#note{font-size:14px;color:var(--fg);background:var(--bg);border:1px solid var(--line);border-radius:5px;padding:6px}
#focusXYZ{width:20ch;cursor:text}#note{width:100%;margin-top:9px}
#votes{margin-left:auto}#download{background:#bedde5;color:#0a1e26;font-weight:600}
#summary{padding-top:7px;color:var(--ref)}#summary:empty{display:none}
footer{padding-top:15px}p{margin:7px 0}.tick{display:block;width:100%;padding-top:6px}
@media(max-width:820px){body{padding:12px}.grid{grid-template-columns:1fr;gap:13px}.top{align-items:flex-start}#votes{margin-left:0}nav{gap:5px}.actions{gap:6px}.map img{max-height:none}}
</style></head>
<body>
<header>
<div>
<span class="mark"><svg width="26" height="22" viewBox="0 0 26 22" fill="none" stroke="#abd3df" stroke-width="2"><path d="M1 7Q5 1 13 5T25 3M1 13Q5 7 13 11T25 9M1 19Q5 13 13 17T25 15"/></svg>SCROLL LAYERS</span>
<h1>PHerc. 211 &nbsp;·&nbsp; Surface review</h1>
</div>
<nav id="sites" aria-label="Review locations"></nav>
<button id="reveal" type="button" aria-pressed="false">Reveal methods</button>
</header>
<div class="row top"><span id="overview"></span><span class="num small" id="coord"></span></div>
<div class="map" id="map"><img id="panorama" alt="Full surface in native CT, sampled at one sixth scale"><div id="cursor"></div></div>
<div class="grid">
<section>
<h2>Which surface follows the papyrus here?</h2>
<div class="thumbs">
<button class="thumb" id="aPanel" aria-pressed="true"><img id="aImage" alt="Surface A detail"><strong class="a" id="aName">A</strong></button>
<button class="thumb" id="bPanel" aria-pressed="false"><img id="bImage" alt="Surface B detail"><strong class="b" id="bName">B</strong></button>
</div>
<p class="small">Select a detail to switch the overview. Each crop is 200 × 140 nominal voxels. Hatching marks gaps. The A/B order is shuffled each time you open this file.</p>
<div id="choice" role="group" aria-label="Your judgment"></div>
<input id="note" type="text" autocomplete="off" placeholder="Optional note on this location" maxlength="800" aria-label="Site note">
<div class="small" id="summary" aria-live="polite"></div>
</section>
<section>
<h2>Native XY section</h2>
<div id="xy"><img id="slice" width="256" alt="Measured XY section"><canvas id="overlay" width="1024" height="512"></canvas></div>
<div class="slider"><button id="prev" aria-label="Previous plane">−</button><input id="plane" aria-label="Slice" type="range" min="0" max="4" value="2" step="1"><button id="next" aria-label="Next plane">+</button><output class="num" id="z"></output></div>
<div class="row over"><label class="a"><input type="checkbox" id="showA" checked>A</label><label class="b"><input type="checkbox" id="showB" checked>B</label><label class="r"><input type="checkbox" id="showR">Published trace</label><label><input id="raw" type="checkbox">CT only</label></div>
<div class="row"><label class="small">VC3D Focus <input id="focusXYZ" class="num" readonly aria-label="Copy this XYZ to the VC3D Focus field"></label><span id="xyhelp" class="small num"></span></div>
</section>
</div>
<div class="actions">
<button id="advance" type="button">Next site →</button><span id="votes" class="small" aria-live="polite"></span>
<button id="download" type="button">Save review JSON</button>
</div>
<footer>Five locations selected by the reconstruction’s priority score, one per band. These are challenging examples. They cannot estimate overall accuracy. The reference is a prior trace. A line near it can still land on the wrong winding. Check adjacent native slices in VC3D before editing.
<p>CT and reference from the Vesuvius Challenge · acquisition 20250821151803 · 9.362 µm per voxel · display 36–178 · CC BY-NC 4.0 · Full credits in README.txt. This viewer works offline. Click the Focus coordinates to select them. Copy them into VC3D and press Enter to inspect that XY plane. Save your choices before reloading. The viewer sends nothing.</p></footer>
<script id="data" type="application/json">@@SAMPLE@@</script>
<script>
"use strict";
const $=id=>document.getElementById(id);
const data=JSON.parse($("data").textContent);
const names=["Cubic interpolation","Scroll Layers"];
const colors=["#ffbf69","#67dcff","#cbff99"];
const choices=["A","B","Both","Neither","Unclear"];
let site=0, focus=0, revealed=false;
const votes=data.sites.map(()=>null);
const notes=data.sites.map(()=>"");
const seen=data.sites.map(()=>({names:false,trace:false}));
const atVote=data.sites.map(()=>null);
const first=[0,1,0,1,Number(Math.random()>.5)];
for(let i=first.length-1;i>0;i--) {
  const j=Math.floor(Math.random()*(i+1));
  [first[i],first[j]]=[first[j],first[i]];
}
data.sites.forEach((s,i)=>{
  if(s.methods[0]===first[i])return;
  s.methods.reverse(); s.views.reverse();
  s.cuts.forEach(t=>{[t.lines[0],t.lines[1]]=[t.lines[1],t.lines[0]];});
});
const image=bytes=>"data:image/png;base64,"+bytes;
function position(k, el, attr) {el.style[attr]=(100*k).toFixed(4)+"%";}
function active(el,flag) {el.setAttribute("aria-pressed",String(flag));}
function pushButton(target,name,fn) {
  const b=document.createElement("button");
  b.textContent=name; b.type="button"; b.onclick=fn;
  $(target).appendChild(b); return b;
}
const nav=data.sites.map((_,k)=>pushButton("sites",String(k+1),()=>openSite(k)));
const replies=choices.map(name=>pushButton("choice",name,()=>{
  votes[site]=(votes[site]===name?null:name);
  atVote[site]=votes[site]===null?null:{...seen[site]};
  updateVotes();
}));
function updateVotes() {
  replies.forEach((b,k)=>active(b,choices[k]===votes[site]));
  nav.forEach((b,k)=>{active(b,k===site); b.classList.toggle("done",votes[k]!==null);});
  $("votes").textContent=votes.filter(Boolean).length+" / "+votes.length+" sites reviewed";
}
function paintSlice() {
  const s=data.sites[site], j=Number($("plane").value), cut=s.cuts[j];
  if(revealed)seen[site].names=true;
  if(!$("raw").checked&&$("showR").checked)seen[site].trace=true;
  $("focusXYZ").value=[s.origin[0]+data.width/2,s.origin[1]+data.height/2,cut.z].join(", ");
  $("slice").src=image(cut.image);
  $("z").textContent="Z "+cut.z;
  $("prev").disabled=j===0; $("next").disabled=j===s.cuts.length-1;
  $("xyhelp").textContent="Origin "+s.origin.join(", ");
  const c=$("overlay").getContext("2d");
  c.setTransform(4,0,0,4,0,0);
  c.clearRect(0,0,data.width,data.height);
  if($("raw").checked)return;
  const visible=["showA","showB","showR"].map(id=>$(id).checked);
  const draw=(m,w,color)=>{
    c.beginPath();
    for(const [x,y,u,v] of cut.lines[m]) {c.moveTo(x,y); c.lineTo(u,v);}
    c.lineCap="round"; c.strokeStyle=color; c.lineWidth=w; c.stroke();
  };
  cut.lines.forEach((_,m)=>{if(visible[m])draw(m,2.4,"rgba(4,12,16,0.82)");});
  const order=[2,1-focus,focus];
  for(const m of order)if(visible[m])draw(m, m===focus ? .83 : .68,colors[m]);
}
function showOverview(k) {
  focus=k;
  const s=data.sites[site], letter=["A","B"][k], method=s.methods[k];
  $("panorama").src=image(data.maps[method]);
  $("overview").textContent="Site "+(site+1)+" of 5   /   "+letter+
    (revealed?" · "+names[method]:"")+"   /   full crop at 1:6";
  const cur=$("cursor");
  position(s.col/data.shape[1],cur,"left"); position(s.row/data.shape[0],cur,"top");
  cur.style.borderColor=colors[k];
  active($("aPanel"),k===0);active($("bPanel"),k===1);
  $("aName").textContent=revealed?"A · "+names[s.methods[0]]:"A";
  $("bName").textContent=revealed?"B · "+names[s.methods[1]]:"B";
  paintSlice();
}
function openSite(k) {
  site=k; const s=data.sites[site];
  $("coord").textContent="Review vertex   "+s.xyz.map(x=>x.toFixed(1)).join("   ·   ");
  $("aImage").src=image(s.views[0]); $("bImage").src=image(s.views[1]);
  $("plane").value="2"; $("raw").checked=true;
  $("showA").checked=true; $("showB").checked=true; $("showR").checked=false;
  revealed=false; active($("reveal"),false); $("reveal").textContent="Reveal methods";
  $("note").value=notes[k];
  $("advance").textContent=k===data.sites.length-1?"First site ↺":"Next site →";
  showOverview(0); updateVotes();
}
$("aPanel").onclick=()=>showOverview(0);
$("bPanel").onclick=()=>showOverview(1);
$("map").onclick=e=>{
  const r=e.currentTarget.getBoundingClientRect();
  const x=(e.clientX-r.left)*data.shape[1]/r.width;
  let idx=0;
  data.sites.forEach((s,i)=>{if(Math.abs(s.col-x)<Math.abs(data.sites[idx].col-x))idx=i;});
  openSite(idx);
};
$("reveal").onclick=()=>{
  revealed=!revealed;active($("reveal"),revealed);
  $("reveal").textContent=revealed?"Hide methods":"Reveal methods";
  showOverview(focus);
};
$("advance").onclick=()=>openSite((site+1)%data.sites.length);
$("plane").oninput=paintSlice;
$("prev").onclick=()=>{$("plane").stepDown();paintSlice();};
$("next").onclick=()=>{$("plane").stepUp();paintSlice();};
$("focusXYZ").onclick=()=>$("focusXYZ").select();
$("note").oninput=()=>{notes[site]=$("note").value;};
$("raw").onchange=paintSlice;
for(const id of ["showA","showB","showR"]) $(id).onchange=()=>{
  $("raw").checked=false; paintSlice();
};
function decisions() {
  return {version:2, scan:data.scan, volume:data.volume, geometry:data.geometry,
    sites:data.sites.map((s,k)=>({id:k+1, xyz:s.xyz, row:s.row, col:s.col,
      method_a:names[s.methods[0]],method_b:names[s.methods[1]],vote:votes[k],note:notes[k],
      visible_before_vote:atVote[k],xy_focus:[s.origin[0]+data.width/2,s.origin[1]+data.height/2,s.cuts[2].z]}))};
}
$("download").onclick=()=>{
  const a=document.createElement("a");
  const file=new Blob([JSON.stringify(decisions(),null,2)+"\n"],{type:"application/json"});
  const link=URL.createObjectURL(file);
  a.href=link; a.download="PHerc0211-review.json";
  document.body.appendChild(a); a.click(); a.remove();
  setTimeout(()=>URL.revokeObjectURL(link),1200);
  $("summary").textContent="Review file prepared. Keep it with the original packet.";
};
openSite(0);
</script></body></html>
'''
