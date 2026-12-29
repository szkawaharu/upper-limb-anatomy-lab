// Static research comparison of exact prior individual and shared paired
// endpoint meshes, only at the exactly matched 90-degree right p90 pose. Select precise trapezius and deltoids independently.
const qa2330DeltGPU=new Map();let qa2330DeltMode='stock';let qa2330DeltDraw=[];
async function qa2330LoadDelt(){
 const m=await(await fetch('./payload/deltoid-compare.json')).json(),receipts=[];
 for(const [mode,rows]of Object.entries(m))for(const r of rows){
  const v=await(await fetch('./payload/'+r.v)).arrayBuffer(),f=await(await fetch('./payload/'+r.f)).arrayBuffer();
  if(await sha1730(v)!==r.vSHA||await sha1730(f)!==r.fSHA)throw Error('deltoid payload mismatch');
  const a=new Float32Array(v),b=new Uint32Array(f),pts=Array.from({length:r.vertices},(_,i)=>[a[3*i],a[3*i+1],a[3*i+2]]);
  const sent=[],old=gl.bufferData;gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...args)};
  let g;try{g=gpu(mesh(pts,Array.from(b)))}finally{gl.bufferData=old}
  const sourceBytes=new Uint8Array(v),received=sent[0],uploadSHA=received?await sha1730(received):null,stats={kind:r.kind,mode,vertices:r.vertices,sourceBytes:sourceBytes.length,sentCount:sent.length,sentLengths:sent.map(s=>s.length),expected:r.vSHA,uploadSHA,qa83Mode,software:SOFTWARE};
 if(sent.length!==3||uploadSHA!==r.vSHA){const different=[];if(received)for(let i=0;i<Math.min(received.length,sourceBytes.length)&&different.length<12;i++)if(received[i]!==sourceBytes[i])different.push([i,sourceBytes[i],received[i]]);throw Error('deltoid position upload mismatch '+JSON.stringify({...stats,different}));}
 console.log('DELTOID90_UPLOAD',JSON.stringify(stats));
  const ix=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].buffer):new Uint16Array(sent[2].buffer);
  const expectedIndex=g.indexType===gl.UNSIGNED_INT?new Uint32Array(b):new Uint16Array(b);if(ix.length!==b.length||await sha1730(new Uint8Array(ix.buffer))!==await sha1730(new Uint8Array(expectedIndex.buffer))||ix.some((x,i)=>x!==b[i]))throw Error('lat index mismatch');
  qa2330DeltGPU.set(mode+'-'+r.kind,g);receipts.push({mode,kind:r.kind,positionSHA:r.vSHA,faceSHA:r.fSHA,vertices:r.vertices,faces:r.faces,indexExact:true});
 }
 return receipts;
}
const qa2330DeltPrev=v73DrawMuscle;const qa0030BoneExpected={"clavicle":{"q":[0.06711011378480086,-0.021562428577049597,0.11798478414449257,0.9905104164076358],"p":[0.005051832,1.7020786415000002,-0.24003891850000003],"rest":[0.005051832,1.7020786415000002,-0.24003891850000003]},"scapula":{"q":[0.19397848436200904,0.11648661322068549,0.1621199705055305,0.9604792198211672],"p":[0.6869794684300369,1.9048358488372912,0.18515808233217673],"rest":[0.7390595895000001,1.790368874,0.134615219]},"humerus":{"q":[0.7313556679520705,0.08301367607799638,-0.07760504986983258,0.6724619489406812],"p":[0.7967672315155822,1.8005215528752907,0.04946748791512673],"rest":[0.824725116,1.61447228,0.07922055800000001]}};
function qa89BoneMatch(b){return Object.keys(qa0030BoneExpected).every(n=>Object.keys(qa0030BoneExpected[n]).every(k=>qa0030BoneExpected[n][k].every((v,i)=>Math.abs(v-b[n][k][i])<1e-12)))}
function qa0030Own90(){const p=v56ReadPose();return v56Side==='right'&&!v56DrawMirror&&p.elev===88&&p.plane===90&&!Object.entries(p).some(([k,v])=>!['elev','plane'].includes(k)&&(typeof v==='boolean'?v:Number(v)!==0))&&qa89BoneMatch(qa2230Bones())}

v73DrawMuscle=function(spec,m){
 const k=spec.id==='v59Lat'?'lat':null;
 if(k&&qa0030Own90()&&(qa2330DeltMode==='all'&&k!=='lev'||qa2330DeltMode==='all-lev'||qa2330DeltMode==='old-lat'||qa2330DeltMode==='trap-only'&&k==='trap'||qa2330DeltMode==='pair'&&k!=='trap')){
  const g=qa2330DeltGPU.get((qa2330DeltMode==='old-lat'?'baseline':'repaired')+'-'+k);if(!g)throw Error('missing candidate');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa2330DeltDraw.push({mode:qa2330DeltMode,kind:k,angle:settings.elev,indexCount:g.count});return true
 }
 return qa2330DeltPrev(spec,m)
};
window.__qa2330.loadDelt=qa2330LoadDelt;
window.__qa2330.compareDelt=async function(view,mode,tint){
 qa2330DeltMode='stock';this.setup(88,view);$('elev').step='any';$('elev').value='88';update();render();gl.finish();if(v56ReadPose().elev!==88)throw Error('88-degree diagnostic slider failed '+JSON.stringify(v56ReadPose()));qa2330DeltMode=mode;
 if(view==='oblique315'){state.yaw=315*Math.PI/180;state.target=[.67,1.48,.10];state.zoom=2.20}
 if(view==='right-lateral'){state.yaw=Math.PI/2;state.target=[.78,1.22,.05];state.zoom=2.4}if(view==='right-oblique'){state.yaw=Math.PI/4;state.target=[.67,1.36,.1];state.zoom=2.4}if(view==='front'){state.yaw=Math.PI;state.target=[.67,1.48,.10];state.zoom=2.20}
 qa2330DeltDraw=[];const pending=this.capture(tint);const exactDraws=qa2330DeltDraw.slice();const c=await pending;c.deltoidDraw=exactDraws;c.exactBoneMatch=qa89BoneMatch(c.bones);return c
};

qa2330Colors.v58Levator=[1,.35,.05];
