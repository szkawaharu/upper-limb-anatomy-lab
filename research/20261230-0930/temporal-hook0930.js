// Static exact prior native pair, guarded to the same 87-degree right p90 bone pose.
let qa0730Manifest=null,qa0730Mode='stock',qa0730Meshes=new Map(),qa0730Draws=[],qa0730SetupKey=null,qa0730Angle=87;
async function qa0730Load(){
 const m=await(await fetch('/payload/manifest.json')).json();qa0730Manifest=m;const receipts=[];
 for(const r of m.rows){
  const v=await(await fetch('/payload/'+r.v)).arrayBuffer(),f=await(await fetch('/payload/'+r.f)).arrayBuffer();
  if(await sha1730(v)!==r.vSHA||await sha1730(f)!==r.fSHA)throw Error('native payload mismatch '+r.kind);
  const a=new Float32Array(v),b=new Uint32Array(f),pts=Array.from({length:r.vertices},(_,i)=>[a[3*i],a[3*i+1],a[3*i+2]]),sent=[],old=gl.bufferData;
  gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...args)};
  let g;try{g=gpu(mesh(pts,Array.from(b)))}finally{gl.bufferData=old}
  if(sent.length!==3||await sha1730(sent[0])!==r.vSHA)throw Error('position upload mismatch '+r.kind);
  const expected=g.indexType===gl.UNSIGNED_INT?new Uint32Array(b):new Uint16Array(b),actual=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].buffer):new Uint16Array(sent[2].buffer);
  if(actual.length!==b.length||actual.some((x,i)=>x!==b[i])||await sha1730(expected)!==await sha1730(actual))throw Error('index upload mismatch '+r.kind);
  qa0730Meshes.set(r.angle+'-'+r.mode+'-'+r.kind,g);receipts.push({...r,actualPosition:await sha1730(sent[0]),actualIndex:await sha1730(sent[2]),normalSHA:await sha1730(sent[1]),indexExact:true});
 }
 return receipts;
}
function qa0730BoneMatch(){const b=qa2230Bones(),e=qa0730Manifest.poses[String(qa0730Angle)]?.bones;return !!e&&Object.keys(e).every(n=>Object.keys(e[n]).every(k=>e[n][k].every((v,i)=>Math.abs(v-b[n][k][i])<=1e-12)))}
function qa0730GuardInfo(){const b=qa2230Bones(),e=qa0730Manifest.poses[String(qa0730Angle)]?.bones;return {side:v56Side,mirror:v56DrawMirror,sync:settings.sync,pose:v56ReadPose(),boneMatch:qa0730BoneMatch(),boneMaxDiff:e?Math.max(...Object.keys(e).flatMap(n=>Object.keys(e[n]).flatMap(k=>e[n][k].map((v,i)=>Math.abs(v-b[n][k][i]))))):null}}
function qa0730Guard(){
 const p=v56ReadPose();return v56Side==='right'&&!v56DrawMirror&&p.elev===qa0730Angle&&!!qa0730Manifest.poses[String(qa0730Angle)]&&p.plane===90&&settings.sync&&!Object.entries(p).some(([k,v])=>!['elev','plane'].includes(k)&&(typeof v==='boolean'?v:Number(v)!==0))&&qa0730BoneMatch();
}
const qa0730Prior=v73DrawMuscle;v73DrawMuscle=function(spec,m){
 const k=spec.id==='v59Lat'?'lat':spec.id==='v58Serratus'?'serr':spec.id==='v59TrapUpper'?'trap':null;
 if(k&&qa0730Mode!=='stock'&&qa0730Manifest&&qa0730Guard()){
  const g=qa0730Meshes.get(qa0730Angle+'-'+qa0730Mode+'-'+k);if(!g)throw Error('missing exact pair');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa0730Draws.push({kind:k,mode:qa0730Mode,indexCount:g.count});return true;
 }
 return qa0730Prior(spec,m);
};
window.__qa0730={load:qa0730Load,async frame(view,mode,angle=87,plane=90){
 qa0730Angle=angle;const setupKey=[view,angle,plane].join('/');if(qa0730SetupKey!==setupKey){qa0730Mode='stock';__qa2330.setup(angle,view);$('plane').value=String(plane);update();qa0730SetupKey=setupKey;
 if(view==='lateral'){state.yaw=Math.PI/2;state.target=[.78,1.22,.05];state.zoom=2.4}
 if(view==='oblique'){state.yaw=Math.PI/4;state.target=[.67,1.36,.1];state.zoom=2.4}}
 qa0730Mode=mode;qa0730Draws=[];const pending=__qa2330.capture();const drawSnapshot=qa0730Draws.slice();const r=await pending;r.draws=drawSnapshot;r.guard=qa0730Guard();r.guardInfo=qa0730GuardInfo();return r;
}};
