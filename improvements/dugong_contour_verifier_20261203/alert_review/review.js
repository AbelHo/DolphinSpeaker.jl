"use strict";
const el = id => document.getElementById(id);
const asset = filename => window.embeddedMedia?.[filename] || "assets/"+filename;
const storageKey = "dugong-alert-review/" + PACKET_ID;
const audio = el("audio"), plot = el("plot");
const X=56,Y=10,W=925,H=265;
const tasks = {
  extent:["Call boundaries","Follow the band through the amber box. Switch to Sequence to see where it begins and ends.",
    "How much of the call does this box cover?",["Whole call","Part of a longer call","Several separate calls","No target in box","Uncertain"]],
  presence:["Alert verification","Listen to the selected alert. Use the surrounding sound if a pulse or another tone overlaps it.",
    "Can you identify a chirp or trill inside the amber box?",["Target present","No target in box","Call only outside box","Uncertain"]],
  shape:["Call and trace","Check the sound inside the box. If the track is clear, you can mark its bends directly on the plot.",
    "What vocalization is inside the amber box?",["Chirp","Trill","Other sound only","Uncertain"]]
};
const toolNames=["Navigate","Call start","Call end","Contour point"];
const soundKinds=["Pulse or click","Engine or steady harmonic","Other tonal sound","Diffuse noise","Source unknown"];
let answers={}, index=0, view="Detail", activeTool="Navigate", newSegment=false, stopAt=null;
function current(){return CASES[index];}
function state(){return answers[current().id] || {marks:[]};}
function button(parent,label,fn,chosen){
  const b=document.createElement("button"); b.type="button";b.textContent=label;
  if(chosen!==undefined)b.setAttribute("aria-pressed",String(chosen));
  b.onclick=fn;parent.append(b);return b;
}
function validEntry(c,r){
  const marksOk=Array.isArray(r?.marks)&&r.marks.every(m=>m&&["Call start","Call end","Contour point"].includes(m.tool)&&
    Number.isInteger(m.sample)&&m.sample>=c.start&&m.sample<=c.end&&Number.isFinite(m.hz)&&m.hz>=0&&m.hz<=c.rate/2&&Number.isSafeInteger(m.segment)&&m.segment>=0);
  return marksOk&&(!r.verdict||tasks[c.task][3].includes(r.verdict))&&(!r.detail||[...soundKinds,"Chirp","Trill","Subtype unclear","Whole call","Partial call","Boundaries unclear"].includes(r.detail));
}
function validate(entries){
  if(!entries||typeof entries!=="object"||Array.isArray(entries))throw Error("Invalid response list.");
  for(const [id,r] of Object.entries(entries)){
    const c=CASES.find(c=>c.id===id); if(!c||!validEntry(c,r))throw Error("A case or mark does not match this packet.");
  }
  return entries;
}
function persist(){
  let message="Saved in this browser";
  try{localStorage.setItem(storageKey,JSON.stringify(answers));}catch{message="Browser storage unavailable. Export to keep your work.";}
  el("save").textContent=message; updateProgress();
}
function change(patch){
  answers[current().id]={...state(),...patch};persist();decisions();draw();
}
function updateProgress(){
  const n=Object.values(answers).filter(r=>r.verdict).length;
  el("count").textContent=n+" / "+CASES.length+" reviewed"; el("progress").max=CASES.length;el("progress").value=n;
  [...el("list").options].forEach((o,i)=>o.textContent=(answers[CASES[i].id]?.verdict?"✓ ":"")+String(i+1).padStart(2,"0")+" · "+tasks[CASES[i].task][0]);
}
function decisions(){
  const c=current(), r=state(), task=tasks[c.task]; el("question").textContent=task[2];
  const choices=el("answers");choices.replaceChildren();
  for(const v of task[3])button(choices,v,()=>{
    if(state().verdict!==v)change({verdict:v,detail:null});
  },r.verdict===v);
  const follow=el("follow");follow.replaceChildren();
  if(!r.verdict)return;
  let question="", options=[];
  if(["No target in box","Call only outside box","Other sound only"].includes(r.verdict)){
    question="If recognizable, what produced the alert?";options=soundKinds;
  }else if(r.verdict==="Uncertain"){
    follow.textContent="Uncertainty recorded. You can move to the next case.";
  }else if(["Chirp","Trill"].includes(r.verdict)){
    question="Does the box capture the whole call?";options=["Whole call","Partial call","Boundaries unclear"];
  }else{
    question="Which call type can you identify?";options=["Chirp","Trill","Subtype unclear"];
  }
  if(question){
    const p=document.createElement("p");p.textContent=question; follow.append(p);
    const div=document.createElement("div");div.className="choices";follow.append(div);
    for(const v of options)button(div,v,()=>change({detail:v}),r.detail===v);
  }
}
function svg(tag,attrs,parent=plot,txt=null){
  const n=document.createElementNS("http://www.w3.org/2000/svg",tag);
  for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);
  if(txt!==null)n.textContent=txt;parent.append(n);return n;
}
function draw(){
  const c=current(),[start,end,lo,hi]=c.views[view],sx=s=>X+(s-start)*W/(end-start),fy=h=>Y+(hi-h)*H/(hi-lo);
  plot.replaceChildren();
  const defs=svg("defs",{});svg("rect",{x:X,y:Y,width:W,height:H},svg("clipPath",{id:"area"},defs));
  const g=svg("g",{"clip-path":"url(#area)"});
  svg("image",{href:asset(c.id+"-"+Object.keys(c.views).indexOf(view)+".jpg"),x:X,y:Y,width:W,height:H,preserveAspectRatio:"none"},g);
  function rect(b,color,dash,weight){
    if(b.start>end || b.end<start || b.low>hi || b.high<lo)return;
    svg("rect",{x:sx(b.start),y:fy(b.high),width:sx(b.end)-sx(b.start),height:fy(b.low)-fy(b.high),fill:"none",stroke:color,"stroke-width":weight,"stroke-dasharray":dash,"vector-effect":"non-scaling-stroke"},g);
  }
  if(el("others").checked)c.neighbors.forEach(b=>rect(b,"#a3d6f4","3 4",1));
  if(el("raven").checked)c.reference.forEach(b=>rect(b,"#c7aaff","7 3",2));
  rect(c.box,"#ffbd53","",2.5);
  let previous=null;
  for(const mark of state().marks){
    const x=sx(mark.sample),y=fy(mark.hz);
    if(mark.tool==="Contour point"){
      if(previous && previous.segment===mark.segment)svg("line",{x1:sx(previous.sample),y1:fy(previous.hz),x2:x,y2:y,stroke:"#68f6d2","stroke-width":2},g);
      svg("circle",{cx:x,cy:y,r:3.6,fill:"#68f6d2",stroke:"#16383a"},g);previous=mark;
    }else{
      svg("line",{x1:x,y1:Y,x2:x,y2:Y+H,stroke:"#68f6d2","stroke-dasharray":"4 3"},g);
      svg("text",{x:x+3,y:Y+15,fill:"#68f6d2","font-size":14},g,mark.tool);
    }
  }
  const cursor=sx(c.start+audio.currentTime*c.rate);
  svg("line",{id:"cursor",x1:cursor,x2:cursor,y1:Y,y2:Y+H,stroke:"white",opacity:.8},g);
  for(let i=0;i<=4;i++){
    const y=Y+H*i/4;
    svg("text",{x:X-7,y:y+4,fill:"#d2dfe2","text-anchor":"end","font-size":13},plot,((hi-(hi-lo)*i/4)/1000).toFixed(1));
  }
  for(let i=0;i<=5;i++){
    const x=X+W*i/5;
    svg("text",{x,y:Y+H+18,fill:"#d2dfe2","text-anchor":"middle","font-size":13},plot,((start+(end-start)*i/5-c.start)/c.rate).toFixed(2));
  }
  svg("text",{x:X,y:319,fill:"#d2dfe2","font-size":13},plot,"kHz  /  time from clip start (s)");
  el("peerKey").hidden=!el("others").checked;el("refKey").hidden=!el("raven").checked;el("pointKey").hidden=!state().marks.length;
  el("marks").textContent=state().marks.length+" marks";el("undo").disabled=!state().marks.length;
}
function chooseTool(t){
  activeTool=t;if(t!=="Contour point")newSegment=false;
  const row=el("tools");row.replaceChildren();
  toolNames.forEach(name=>button(row,name,()=>chooseTool(name),activeTool===name));
  el("gap").disabled=t!=="Contour point" || !state().marks.some(m=>m.tool==="Contour point");
  plot.style.cursor=t==="Navigate"?"pointer":"crosshair";
  el("markHelp").textContent=t==="Navigate"?"Choose a tool, then click the spectrogram. Sequence shows the surrounding call.":t==="Contour point"?"Click along the visible ridge in time order. Start a new segment after a gap.":"Click the time where the selected call "+(t==="Call start"?"starts.":"ends.");
}
function setView(v){
  view=v;const row=el("views");row.replaceChildren();
  Object.keys(current().views).forEach(name=>button(row,name,()=>setView(name),view===name));draw();
}
plot.onclick=e=>{
  const pt=new DOMPoint(e.clientX,e.clientY).matrixTransform(plot.getScreenCTM().inverse());
  if(pt.x<X||pt.x>X+W||pt.y<Y||pt.y>Y+H)return;
  const c=current(),[start,end,lo,hi]=c.views[view],sample=Math.round(start+(pt.x-X)*(end-start)/W),hz=Math.round(hi-(pt.y-Y)*(hi-lo)/H);
  if(activeTool==="Navigate"){stopAt=null;audio.currentTime=(sample-c.start)/c.rate;draw();return;}
  const marks=state().marks.slice();const prev=marks.filter(m=>m.tool==="Contour point").at(-1);
  if(activeTool==="Contour point" && prev && !newSegment && sample<=prev.sample){el("save").textContent="Place the next point later in time, or start a new segment.";return;}
  const segment=(prev?.segment||0)+(newSegment?1:0);
  const other=marks.find(m=>m.tool===(activeTool==="Call start"?"Call end":"Call start"));
  if(other && (activeTool==="Call start"&&sample>=other.sample||activeTool==="Call end"&&sample<=other.sample)){el("save").textContent="The start must come before the end.";return;}
  if(activeTool!=="Contour point"&&marks.some(m=>m.tool===activeTool)){el("save").textContent="Undo the existing boundary before marking it again.";return;}
  marks.push({tool:activeTool,sample,hz,segment});newSegment=false;change({marks});chooseTool(activeTool);
};
el("markPanel").ontoggle=()=>{if(!el("markPanel").open)chooseTool("Navigate");};
el("gap").onclick=()=>{newSegment=true;el("save").textContent="Next click starts a separate contour segment.";};
el("undo").onclick=()=>{newSegment=false;change({marks:state().marks.slice(0,-1)});chooseTool(activeTool);};
function show(i){
  audio.pause();stopAt=null;index=i;const c=current();audio.src=asset(c.id+".wav");audio.playbackRate=Number(el("speed").value);
  el("list").value=String(i);el("prev").disabled=i===0;el("next").disabled=i===CASES.length-1;
  const task=tasks[c.task];el("title").textContent=task[0];el("instruction").textContent=task[1];
  el("alertLabel").textContent="━ Selected alert · predicted "+c.box.kind+" · "+((c.box.end-c.box.start)/c.rate).toFixed(2)+" s";
  el("source").textContent=c.file+" · candidate "+c.box.id+" · predicted "+c.box.kind+" · "+((c.box.end-c.box.start)/c.rate).toFixed(3)+" s · "+(c.box.low/1000).toFixed(2)+"–"+(c.box.high/1000).toFixed(2)+" kHz";
  el("others").checked=false;el("raven").checked=false;el("nOthers").textContent="("+c.neighbors.length+")";el("markPanel").open=false;
  chooseTool("Navigate");setView("Detail");decisions();updateProgress();
}
function playRegion(context){
  const c=current();audio.pause();const pad=.1;audio.currentTime=context?0:Math.max(0,(c.box.start-c.start)/c.rate-pad);
  stopAt=context?null:Math.min((c.end-c.start)/c.rate,(c.box.end-c.start)/c.rate+pad);
  audio.playbackRate=Number(el("speed").value);audio.preservesPitch=false;
  audio.play().catch(e=>el("save").textContent="Playback unavailable: "+e.message);
}
function updateCursor(){
  const c=current(),[a,b]=c.views[view],x=X+(c.start+audio.currentTime*c.rate-a)*W/(b-a);
  const line=el("cursor");if(line){line.setAttribute("x1",x);line.setAttribute("x2",x);}
  if(stopAt!==null&&audio.currentTime>=stopAt){audio.pause();stopAt=null;}
}
let raf=0;
function frame(){updateCursor();if(!audio.paused)raf=requestAnimationFrame(frame);}
audio.onplay=()=>{cancelAnimationFrame(raf);frame();};audio.ontimeupdate=updateCursor;
el("play").onclick=()=>playRegion(false);el("context").onclick=()=>playRegion(true);
el("speed").onchange=()=>{audio.playbackRate=Number(el("speed").value);audio.preservesPitch=false;};
el("others").onchange=draw;el("raven").onchange=()=>{
  if(el("raven").checked)change({reference_viewed:true});
  else draw();
};
el("list").onchange=()=>show(Number(el("list").value));
el("prev").onclick=()=>show(index-1);el("next").onclick=()=>show(index+1);
el("export").onclick=()=>{
  const metadata=CASES.map(({id,file,arm,box,start,end,rate,table_sha256})=>({id,file,arm,box,start,end,rate,table_sha256}));
  const data={schema:"dugong-alert-review-v1",packet:PACKET_ID,time_unit:"original recording sample",cases:metadata,answers};
  const url=URL.createObjectURL(new Blob([JSON.stringify(data,null,2)],{type:"application/json"}));
  const link=document.createElement("a");link.href=url;link.download=PACKET_ID+"-review.json";link.click();
  setTimeout(()=>URL.revokeObjectURL(url),2000);
};
el("restore").onclick=()=>el("upload").click();
el("upload").onchange=async e=>{
  try{
    const data=JSON.parse(await e.target.files[0].text());
    if(data.schema!=="dugong-alert-review-v1"||data.packet!==PACKET_ID)throw Error("Different review packet.");
    const restored=validate(data.answers);
    if(Object.keys(restored).some(k=>answers[k]&&JSON.stringify(answers[k])!==JSON.stringify(restored[k]))&&!confirm("Replace conflicting local answers with the ones in this file?"))return;
    answers={...answers,...restored};persist();show(index);
  }catch(err){el("save").textContent="Restore failed. "+err.message;}
  finally{e.target.value="";}
};
let initial="Export a copy when you finish.";
try{answers=validate(JSON.parse(localStorage.getItem(storageKey)||"{}"));}catch{initial="Could not load browser progress. Restore a saved review or export this session.";}
CASES.forEach((_,i)=>el("list").add(new Option("",String(i))));
show(Math.max(0,CASES.findIndex(c=>!answers[c.id]?.verdict)));el("save").textContent=initial;
