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
  if(ix.length!==b.length||ix.some((x,i)=>x!==b[i]))throw Error('deltoid index mismatch');
  qa2330DeltGPU.set(mode+'-'+r.kind,g);receipts.push({mode,kind:r.kind,positionSHA:r.vSHA,faceSHA:r.fSHA,vertices:r.vertices,faces:r.faces,indexExact:true});
 }
 return receipts;
}
const qa2330DeltPrev=v73DrawMuscle;const qa0030BoneExpected={"clavicle":{"q":[0.07083118969077062,-0.022109191638218197,0.12103583874222688,0.9898709269152521],"p":[0.005051832,1.7020786415000002,-0.24003891850000003],"rest":[0.005051832,1.7020786415000002,-0.24003891850000003]},"scapula":{"q":[0.19792590446485556,0.1181290298639793,0.16511563265140417,0.9589617805206267],"p":[0.685428549545899,1.9059379469550493,0.18711115088054547],"rest":[0.7390595895000001,1.790368874,0.134615219]},"humerus":{"q":[0.7429905323768183,0.0842580487060592,-0.07632021471934686,0.6595762843309737],"p":[0.7953387776256431,1.803415321819378,0.05016000711979671],"rest":[0.824725116,1.61447228,0.07922055800000001]}};
function qa0030Own90(){const p=v56ReadPose();return v56Side==='right'&&!v56DrawMirror&&p.elev===90&&p.plane===90&&!Object.entries(p).some(([k,v])=>!['elev','plane'].includes(k)&&(typeof v==='boolean'?v:Number(v)!==0))&&JSON.stringify(qa2230Bones())===JSON.stringify(qa0030BoneExpected)}

v73DrawMuscle=function(spec,m){
 const k=spec.id==='v60DeltMid'?'mid':spec.id==='v60DeltPost'?'post':spec.id==='v59TrapUpper'?'trap':null;
 if(k&&qa0030Own90()&&(qa2330DeltMode==='all'||qa2330DeltMode==='trap-only'&&k==='trap'||qa2330DeltMode==='pair'&&k!=='trap')){
  const g=qa2330DeltGPU.get('repaired-'+k);if(!g)throw Error('missing candidate');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa2330DeltDraw.push({mode:qa2330DeltMode,kind:k,angle:settings.elev,indexCount:g.count});return true
 }
 return qa2330DeltPrev(spec,m)
};
window.__qa2330.loadDelt=qa2330LoadDelt;
window.__qa2330.compareDelt=async function(view,mode,tint){
 qa2330DeltMode='stock';this.setup(90,view);qa2330DeltMode=mode;
 if(view==='oblique315'){state.yaw=315*Math.PI/180;state.target=[.67,1.48,.10];state.zoom=2.20}
 if(view==='front'){state.yaw=Math.PI;state.target=[.67,1.48,.10];state.zoom=2.20}
 qa2330DeltDraw=[];const pending=this.capture(tint);const exactDraws=qa2330DeltDraw.slice();const c=await pending;c.deltoidDraw=exactDraws;c.exactBoneMatch=JSON.stringify(c.bones)===JSON.stringify(qa0030BoneExpected);return c
};

let qaBonePalette1530=false;
const qaBoneDraw1530=drawPart;
drawPart=function(g,q,p,color,alpha,kind,skin=null){
 if(!qaBonePalette1530)return qaBoneDraw1530(g,q,p,color,alpha,kind,skin);
 let c=[.25,.25,.25];
 if(!v56DrawMirror&&kind===0){if(g===realMesh.scapula)c=[1,0,0];else if(g===realMesh.clavicle)c=[0,1,0];else if(g===realMesh.humerus)c=[0,0,1]}
 return qaBoneDraw1530(g,q,p,c,alpha,kind,skin)
};
window.__qa2330.boneTint=async function(view,mode){
 qaBonePalette1530=true;
 try{return await this.compareDelt(view,mode,false)}finally{qaBonePalette1530=false}
};
