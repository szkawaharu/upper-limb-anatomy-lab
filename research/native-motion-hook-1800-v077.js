/* Research-only actual app draw path. No product/source change. Exact precomputed native poses. */
const qa1730State={mode:'stock',angle:55,buffers:new Map(),drawn:[],receipts:[],manifest:null};
const qa1730OrigDraw=v73DrawMuscle,qa1730OrigHighlight=highlightColor;
highlightColor=function(id,base,side){const x=qa1730OrigHighlight(id,base,side);return id==='v59Lat'&&!(side==='left'||(side===undefined&&v56DrawMirror))?[.28,.52,.75]:x};
const sha1730=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
async function qa1730Load(){
 const man=await (await fetch('./payload/manifest.json')).json();qa1730State.manifest=man;
 for(const row of man.rows)for(const k of ['trap','lat']){
  const p=row[k],v=await (await fetch('./payload/'+p.v)).arrayBuffer(),f=await (await fetch('./payload/'+p.f)).arrayBuffer();
  const vsha=await sha1730(v),fsha=await sha1730(f);if(vsha!==p.vSHA||fsha!==p.fSHA)throw Error('payload SHA mismatch');
  const z=new Float32Array(v),face=new Uint32Array(f),pts=Array.from({length:p.vertices},(_,i)=>[z[i*3],z[i*3+1],z[i*3+2]]);
  const sent=[],old=gl.bufferData;gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push({target,bytes:data.byteLength,raw:new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice()});return old.call(this,target,data,...args)};
  let g;try{g=gpu(mesh(pts,Array.from(face)))}finally{gl.bufferData=old}
  if(sent.length!==3)throw Error('unexpected actual GL uploads '+sent.length);
  let posSHA=await sha1730(sent[0].raw);if(posSHA!==vsha)throw Error('position upload differs');
  // Index type may be native uint16 or uint32; independently compare every index.
  const ix=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].raw.buffer):new Uint16Array(sent[2].raw.buffer);
  if(ix.length!==face.length||ix.some((x,i)=>x!==face[i]))throw Error('index upload differs');
  qa1730State.buffers.set(row.angle+'-'+k,g);qa1730State.receipts.push({angle:row.angle,kind:k,vsha,fsha,positionUploadSHA:posSHA,faces:face.length/3,vertices:pts.length,indexExact:true,backend:'actual app gpu()/mesh()'});
 }
 return qa1730State.receipts;
}
v73DrawMuscle=function(spec,m){
 const k=spec.id==='v59TrapUpper'?'trap':spec.id==='v59Lat'?'lat':null,mode=qa1730State.mode;
 const ok=k&&!v56DrawMirror&&qa1730State.buffers.has(settings.elev+'-'+k)&&Math.abs(settings.plane-90)<1e-6&&(mode==='both'||mode===k+'-only');
 if(ok){
  const g=qa1730State.buffers.get(settings.elev+'-'+k);if(!g)throw Error('missing native payload');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa1730State.drawn.push({k,angle:settings.elev,indexCount:g.count});return true;
 }
 return qa1730OrigDraw(spec,m);
};
window.__qa1730={
 load:qa1730Load,
 range(a,mode){
  qa1730State.mode=mode; const el=$('elev');el.step='any';el.value=String(a);el.dispatchEvent(new Event('input',{bubbles:true}));el.dispatchEvent(new Event('change',{bubbles:true}));
  return {requested:Number(el.value),mode};
 },
 settled(a){return settings.elev===a&&Number($('elev').value)===a&&!v572Moving},

 setup(a,yaw,mode){
  if(v56Side!=='right')v56ChooseSide('right');
  for(const m of V60_ALL)$(m.id).checked=true;
  for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;
  $('cuffOnly').checked=false;$('normalLevatorEnable').checked=false;$('v62Mode').value='common';medicalFocus=null;
  $('v572Quality').value='light';$('cameraAuto').checked=false;$('v572Fit').checked=false;
  for(const [k,v]of Object.entries({elev:a,plane:90,axial:0,elbow:0,pronation:0,wristFlex:0,fingerCurl:0})){$(k).step='any';$(k).value=String(v)}
  qa1730State.angle=a;qa1730State.mode=mode;v572Moving=false;v572Pending=false;update();
  state.yaw=yaw*Math.PI/180;state.pitch=.075;state.target=[.67,1.48,.10];state.zoom=2.20;render();gl.finish();
  return {a,yaw,mode,side:v56Side,camera:{yaw:state.yaw,pitch:state.pitch,target:state.target,zoom:state.zoom},visible:V60_ALL.filter(q=>v58Visible(q)&&v58Meshes.has(q.id)).map(q=>q.id)};
 },
 async capture(){
  qa1730State.drawn=[];gl.finish();render();gl.finish();
  const raw=new Uint8Array(canvas.width*canvas.height*4);gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,raw);
  const png=canvas.toDataURL('image/png'),error=gl.getError(),sha=await sha1730(raw);
  const bones={};for(const k of ['clavicle','scapula','humerus']){const a=v58Anchor(k);bones[k]={q:a.q,p:a.p,rest:a.rest}}
  return {sha,png,error,width:canvas.width,height:canvas.height,mode:qa1730State.mode,angle:settings.elev,drawn:qa1730State.drawn.slice(),bones,backend:v73Renderer?.backend,head:v73HeadParts.size,torso:v57State.parts.length,visible:V60_ALL.filter(q=>v58Visible(q)&&v58Meshes.has(q.id)).length}
 }
};
