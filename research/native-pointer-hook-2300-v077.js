// Research-only genuine model drag plan and instrumentation. Endpoint
// prediction selects an ordinary pointer path; it never alters joint values.
window.__qa2300={
 prepare(){
  setEdgeWorkspace(true);$('v58Drag2D').checked=true;$('directJointChoice').value='auto';if(!grabMode)$('grabModeToggle').click();
  $('cameraAuto').checked=false;$('v572Fit').checked=false;
  state.yaw=Math.PI;state.pitch=.075;state.target=[.45,1.45,.10];state.zoom=3.45;render();gl.finish();
  return {pose:v56ReadPose(),rect:[canvas.getBoundingClientRect().left,canvas.getBoundingClientRect().top,canvas.clientWidth,canvas.clientHeight],active:v56Side}
 },
 plan(target,steps=1){
  const rect=canvas.getBoundingClientRect(),top=Math.max(0,rect.top),left=Math.max(0,rect.left),bottom=Math.min(innerHeight,rect.bottom),right=Math.min(innerWidth,rect.right);
  const pose=v622Pose(),side=v56Side,engine=v71DragEngine,ranges=Object.fromEntries(['elev','plane','elbow'].map(f=>[f,[+$(f).min,+$(f).max]]));
  if(side!=='right'||pose.plane!==90)throw Error('wrong initial pose '+JSON.stringify({side,pose}));
  const originList=[];for(const h of v621Handles().filter(x=>x.id==='elev'&&x.side===side))for(const t of [.5,.35,.65,.25,.75,.15,.85]){
   const x=Math.round(rect.left+h.a[0]+t*(h.b[0]-h.a[0])),y=Math.round(rect.top+h.a[1]+t*(h.b[1]-h.a[1])),hit=v621Pick(x,y,false);
   if(x<left+10||x>right-10||y<top+10||y>bottom-10||hit?.field!=='elev'||hit?.side!==side)continue;originList.push({x,y,hit});
  }
  if(!originList.length)throw Error('No real shoulder picker '+JSON.stringify({pose,rect:[rect.left,rect.top,rect.width,rect.height],handles:v621Handles()}));
  const a=v622Project(v622Point(pose,'elev'),side),b=v622Project(v622Point({...pose,elev:target},'elev'),side);
  const dir=Math.atan2(b[1]-a[1],b[0]-a[0]);const tried=new Set();
  // Only trusted pointer events later change the model. Integer endpoints
  // keep browser rounding deterministic; search direction around anatomical projection.
  for(const {x,y,hit} of originList.slice(0,4))for(const diff of [0,2,-2,4,-4,6,-6,9,-9,12,-12,16,-16,20,-20,25,-25,30,-30,40,-40,55,-55]){
   const theta=dir+diff*Math.PI/180;
   for(let rad=8;rad<=60;rad++){
    const dx=Math.round(rad*Math.cos(theta)),dy=Math.round(rad*Math.sin(theta)),key=[x,y,dx,dy,steps].join(':');if(tried.has(key))continue;tried.add(key);
    if(x+dx<left+4||x+dx>right-4||y+dy<top+4||y+dy>bottom-4)continue;
    const moves=Array.from({length:steps},(_,i)=>[Math.round(dx*(i+1)/steps),Math.round(dy*(i+1)/steps)]);
    let lock=null,current={...pose},valid=true;const predicted=[];
    for(const [u,v] of [...moves,moves.at(-1)]){
     if(!lock&&Math.hypot(u,v)>=7){const g=v73ViewportStroke({origin:[x,y],anchorPose:pose},u,v);lock=engine.lockDirection({anchor:pose,side,field:'elev',dx:u,dy:v,point:v622Point,project:v622Project,ranges,strokePixels:g.stroke,minStrokePixels:g.min})}
     if(!lock){predicted.push([current.elev,current.plane]);continue}
     lock=engine.refineDirection({lock,anchor:pose,current,side,field:'elev',dx:u,dy:v,point:v622Point,project:v622Project,ranges,strokePixels:.65*Math.min(canvas.clientWidth,canvas.clientHeight),finalize:predicted.length===moves.length});
     const p=engine.solve({lock,current,dx:u,dy:v,point:v622Point,project:v622Project,ranges});current={...current,elev:Math.round(p.elev/2.5)*2.5,plane:p.plane};predicted.push([current.elev,current.plane]);
    }
    if(current.elev===target&&current.plane===90&&valid)return {x,y,hit,dx,dy,moves,predicted,target,initial:pose.elev,rect:[left,top,right,bottom],tried:tried.size,steps};
   }
  }
  throw Error('No direct trusted pointer plan '+JSON.stringify({target,initial:pose.elev,tried:tried.size,originList,dir}));
 }
};
// Static candidate is separate research data. Keep actual original mesh and
// receipts, verify patched bytes/GPU upload and switch generation atomically.
const qa2300CandidateMaps={old:new Map(),next:new Map(),receipts:[],patch:null};
window.__qa2300.loadCandidate=async function(){
 const patch=await(await fetch('./payload/native-common-patch.json')).json();qa2300CandidateMaps.patch=patch;
 for(const row of qa1730State.manifest.rows){
  const p=row.lat,z=patch.rows.find(x=>x.angle===row.angle);if(!z)throw Error('patch angle absent');
  const orig=await(await fetch('./payload/'+p.v)).arrayBuffer(),faces=await(await fetch('./payload/'+p.f)).arrayBuffer();
  if(await sha1730(orig)!==z.oldSHA||await sha1730(faces)!==p.fSHA)throw Error('candidate base mismatch');
  const next=orig.slice(0),dst=new Uint8Array(next),src=Uint8Array.from(atob(z.values),s=>s.charCodeAt(0));if(src.length!==patch.ids.length*12)throw Error('patch size');
  for(let i=0;i<patch.ids.length;i++)dst.set(src.subarray(i*12,i*12+12),patch.ids[i]*12);
  const sha=await sha1730(next);if(sha!==z.newSHA)throw Error('candidate reconstructed SHA mismatch');
  const v=new Float32Array(next),f=new Uint32Array(faces),pts=Array.from({length:p.vertices},(_,i)=>[v[i*3],v[i*3+1],v[i*3+2]]);
  const uploads=[],old=gl.bufferData;gl.bufferData=function(t,data,...args){if(ArrayBuffer.isView(data))uploads.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,t,data,...args)};
  let meshGPU;try{meshGPU=gpu(mesh(pts,Array.from(f)))}finally{gl.bufferData=old}
  if(uploads.length!==3||await sha1730(uploads[0])!==sha)throw Error('candidate GPU array mismatch');
  const indices=meshGPU.indexType===gl.UNSIGNED_INT?new Uint32Array(uploads[2].buffer):new Uint16Array(uploads[2].buffer);
  if(indices.length!==f.length||indices.some((x,i)=>x!==f[i]))throw Error('candidate GPU index mismatch');
  const key=row.angle+'-lat',receipt=qa1730State.receipts.find(x=>x.angle===row.angle&&x.kind==='lat');
  qa2300CandidateMaps.old.set(key,{gpu:qa1730State.buffers.get(key),receipt:{...receipt}});qa2300CandidateMaps.next.set(key,{gpu:meshGPU,receipt:{...receipt,vsha:sha,positionUploadSHA:sha}});
  qa2300CandidateMaps.receipts.push({angle:row.angle,baseSHA:z.oldSHA,candidateSHA:sha,indexExact:true,changed:patch.ids.length});
 }
 return qa2300CandidateMaps.receipts;
};
window.__qa2300.candidate=function(enabled){
 const maps=qa2300CandidateMaps[enabled?'next':'old'];if(maps.size!==3)throw Error('candidate not loaded');
 if(qa2100Pending){qa2100Cancel('candidate-switch');v572Moving=false}
 for(const [key,v]of maps){qa1730State.buffers.set(key,v.gpu);const i=qa1730State.receipts.findIndex(x=>x.angle===v.receipt.angle&&x.kind==='lat');qa1730State.receipts[i]={...v.receipt}}
 qa1730State.generation++;request();
};
window.__qa2300.visual=async function(angle,view,enabled){
 this.candidate(enabled);__qa2230.setup(angle,view==='posterior-close'?0:180,'both');
 if(view==='posterior-close'){const row=qa2300CandidateMaps.patch.rows.find(x=>x.angle===angle);state.target=row.centroid.slice();state.zoom=.75;state.pitch=.075}
 __qa2230.clearDrawn();__qa91.mode('ordinary');__qa91.moving(false);
 const capture=await __qa83.capture(),status=__qa2230.status();
 return {capture,status};
};
