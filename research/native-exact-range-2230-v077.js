/* Research-only actual app draw path. No product/source change. Exact precomputed native poses. */
const qa1730State={mode:'stock',angle:55,buffers:new Map(),drawn:[],receipts:[],manifest:null,generation:0};
const qa1730OrigDraw=v73DrawMuscle,qa1730OrigHighlight=highlightColor;
highlightColor=function(id,base,side){const x=qa1730OrigHighlight(id,base,side);return id==='v59Lat'&&!(side==='left'||(side===undefined&&v56DrawMirror))?[.28,.52,.75]:x};
const sha1730=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
async function qa1730Load(){
 const man=await (await fetch('./payload/manifest.json')).json();qa1730State.manifest=man;qa1730State.generation++;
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

/* Native positions are selected only at exactly validated right p90 poses,
   never interpolated into unprovided angles. All other pose fields zero,
   and byte-equal archived ordinary-WebKit shoulder bone rig required. */
const qa2230ExpectedBones={"50":{"clavicle":{"q":[0.0022203117117494744,-0.027412361441841455,0.057292658738764796,0.9979785488229334],"p":[0.005051832,1.7020786415000002,-0.24003891850000003],"rest":[0.005051832,1.7020786415000002,-0.24003891850000003]},"scapula":{"q":[0.10670191854080503,0.05243210765290871,0.09879428124749041,0.9879803969004533],"p":[0.7026272502959972,1.8707983888260842,0.17450958122269689],"rest":[0.7390595895000001,1.790368874,0.134615219]},"humerus":{"q":[0.4723883780482069,0.05504180631170254,-0.09712464761896557,0.8742919550515271],"p":[0.8116118027332163,1.7311277405144592,0.07470356933514888],"rest":[0.824725116,1.61447228,0.07922055800000001]}},"55":{"clavicle":{"q":[0.010134534672519208,-0.02654972774416523,0.06697918377960221,0.9973495836986653],"p":[0.005051832,1.7020786415000002,-0.24003891850000003],"rest":[0.005051832,1.7020786415000002,-0.24003891850000003]},"scapula":{"q":[0.12092595611456364,0.06472395948869943,0.11028100300994063,0.9843910922905619],"p":[0.700263023851864,1.878323194632212,0.17534949273229405],"rest":[0.7390595895000001,1.790368874,0.134615219]},"humerus":{"q":[0.5100831636454711,0.05913884089282175,-0.09512593470993644,0.8528005747001132],"p":[0.8100279596810722,1.744187381180479,0.06901979278594964],"rest":[0.824725116,1.61447228,0.07922055800000001]}},"52.5":{"clavicle":{"q":[0.006008614602996357,-0.02734369245983147,0.06208997019592687,0.9976778310829021],"p":[0.005051832,1.7020786415000002,-0.24003891850000003],"rest":[0.005051832,1.7020786415000002,-0.24003891850000003]},"scapula":{"q":[0.11374312227597455,0.058429915569549476,0.10448317116703629,0.9862716228526136],"p":[0.7011733900646144,1.87461393470427,0.17538210283565908],"rest":[0.7390595895000001,1.790368874,0.134615219]},"humerus":{"q":[0.49135269948352966,0.05710391278713672,-0.09614817182566172,0.8637518144173307],"p":[0.8105962624512888,1.7376553826051833,0.07234932802977853],"rest":[0.824725116,1.61447228,0.07922055800000001]}}};
const qa2230PayloadVersion='8a89cf1a81bad30fc303ca512e287e340b151aa7bd55713c424ba78a727692ce:c48660aaf446ebcbaf1cbd2d7afa9cd2cfa38cc1d2af421959535e43cf3b6af9';
function qa2230Bones(){const q={};for(const k of ['clavicle','scapula','humerus']){const x=v58Anchor(k);q[k]={q:x.q,p:x.p,rest:x.rest}}return q}
function qa2230Applicability(){
 const p=v56ReadPose(),a=p.elev,expected=qa2230ExpectedBones[a],mode=qa1730State.mode;
 if(mode==='stock')return {applicable:false,reason:'stock mode',angle:a,mode};
 if(v56Side!=='right'||v56DrawMirror)return {applicable:false,reason:'other side',angle:a,mode};
 if(!expected||p.plane!==90)return {applicable:false,reason:'unqualified pose',angle:a,mode};
 const other=Object.entries(p).filter(([k,v])=>k!=='elev'&&k!=='plane'&&(typeof v==='boolean'?v:Number(v)!==0));
 if(other.length)return {applicable:false,reason:'other joint pose',other,angle:a,mode};
 const b=qa2230Bones();if(JSON.stringify(b)!==JSON.stringify(expected))return {applicable:false,reason:'bone reference mismatch',angle:a,mode,bones:b};
 const kinds=mode==='both'?['trap','lat']:mode==='trap-only'?['trap']:mode==='lat-only'?['lat']:[];
 if(!kinds.length||!kinds.every(k=>qa1730State.buffers.has(a+'-'+k)))return {applicable:false,reason:'payload missing',angle:a,mode};
 return {applicable:true,angle:a,mode,kinds,bones:b};
}
function qa2230NativeKey(){
 const a=qa2230Applicability(),rows=qa1730State.receipts.map(r=>[r.angle,r.kind,r.vsha,r.fsha,r.positionUploadSHA,qa1930Mesh(qa1730State.buffers.get(r.angle+'-'+r.kind))]);
 return [qa2230PayloadVersion,qa1730State.generation,qa1730State.mode,a,rows]
}
const qa2230PriorKey=qa1930Key;qa1930Key=function(){return JSON.stringify([qa2230PriorKey(),qa2230NativeKey()])};
const qa2230PriorInactiveKey=qaInactiveKey;qaInactiveKey=function(){const x=qa2230PriorInactiveKey();return {key:JSON.stringify([x.key,qa2230NativeKey()]),handles:x.handles}};
v73DrawMuscle=function(spec,m){
 const k=spec.id==='v59TrapUpper'?'trap':spec.id==='v59Lat'?'lat':null;
 if(k){const a=qa2230Applicability();if(a.applicable&&a.kinds.includes(k)){const g=qa1730State.buffers.get(a.angle+'-'+k);
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa1730State.drawn.push({k,angle:a.angle,indexCount:g.count,at:performance.now(),moving:v572Moving,mode:a.mode});if(qa1730State.drawn.length>320)qa1730State.drawn.shift();return true}}
 return qa1730OrigDraw(spec,m);
};
function qa2230Mode(mode){if(!['stock','both','trap-only','lat-only'].includes(mode))throw Error('mode');if(qa2100Pending){qa2100Cancel('native-mode');v572Moving=false;request()}qa1730State.mode=mode;request()}
let qa2230ReleaseAt=0;
document.addEventListener('change',e=>{if(e.target===$('elev')&&e.isTrusted)qa2230ReleaseAt=performance.now()},true);
// Actual trusted range-input change, after original app handlers and the
// progressive control cancellation listener. Stock and exact known poses
// take the same staged original high path, without fake pointer events.
document.addEventListener('change',e=>{
 if(e.target!==$('elev')||!e.isTrusted||!qa2100On||pointers.size||$('v572Quality').value!=='auto')return;
 if(qa2100Pending)qa2100Cancel('range-release');qa2100BaseFinish();
 if(!qaStageReady()){qa2100Push({kind:'fallback',reason:'range-ineligible',angle:settings.elev,at:performance.now()});return}
 const z={id:++qa2100Seq,pointer:null,angle:settings.elev,requested:+$('elev').value,plane:settings.plane,release:qa2230ReleaseAt||performance.now(),phase:'low'};
 qa2100Pending=z;qa2100Push({kind:'release',...z,at:performance.now(),input:'trusted-range'});v572Moving=true;request();
});
window.__qa2230={
 load:qa1730Load,mode:qa2230Mode,
 setup(angle=50,yaw=180,mode='both'){
  setEdgeWorkspace(false);if(document.body.classList.contains('full-3d'))setImmersive(false);
  const det=$('elev').closest('details');if(det)det.open=true;
  if(v56Side!=='right')v56ChooseSide('right');
  for(const m of V60_ALL)$(m.id).checked=true;for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;
  $('cuffOnly').checked=false;$('normalLevatorEnable').checked=false;$('v62Mode').value='common';medicalFocus=null;
  $('v572Quality').value='auto';$('cameraAuto').checked=false;$('v572Fit').checked=false;
  const pose=v56ReadPose();for(const [k,v]of Object.entries(pose)){const el=$(k);if(!el)continue;if(typeof v==='boolean')el.checked=false;else {el.step='any';el.value='0'}}
  $('elev').step='2.5';$('elev').value=String(angle);$('plane').value='90';qa1730State.mode=mode;
  v572Moving=false;v572Pending=false;update();state.yaw=yaw*Math.PI/180;state.pitch=.075;state.target=[.67,1.48,.10];state.zoom=2.20;render();gl.finish();
  return {app:qa2230Applicability(),pose:v56ReadPose(),bones:qa2230Bones(),camera:{yaw:state.yaw,pitch:state.pitch,target:state.target,zoom:state.zoom}}
 },
 status(){return {app:qa2230Applicability(),pose:v56ReadPose(),bones:qa2230Bones(),mode:qa1730State.mode,sourceVersion:qa2230PayloadVersion,receipts:qa1730State.receipts,drawn:qa1730State.drawn.slice(),visible:V60_ALL.filter(q=>v58Visible(q)&&v58Meshes.has(q.id)).map(q=>q.id)}},
 clearDrawn(){qa1730State.drawn=[]},
 key:qa2230NativeKey
};
