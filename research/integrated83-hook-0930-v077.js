/* Research-only exact selected endpoint. Other body / UI unchanged.
 * No product release, continuous proof or physical device certification. */
let qa94Mode='stock',qa94Data=null,qa94Drawn={};
const qa94RawHash=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
const qa94Raw=async entry=>{
 const parts=await Promise.all(entry.parts.map(async p=>{const b=await(await fetch('/research/integrated83-0930/'+p.name)).arrayBuffer();if(b.byteLength!==p.bytes||await qa94RawHash(b)!==p.sha)throw Error('fixture part mismatch '+p.name);return new Uint8Array(b)}));
 const zipped=new Uint8Array(parts.reduce((n,b)=>n+b.length,0));let i=0;for(const b of parts){zipped.set(b,i);i+=b.length}
 if(await qa94RawHash(zipped)!==entry.compressedSHA)throw Error('fixture zip SHA');
 const out=await new Response(new Blob([zipped]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();if(out.byteLength!==entry.bytes||await qa94RawHash(out)!==entry.sha)throw Error('fixture native SHA');return out;
};
const qa94Geometry=(pos,faces)=>{
 const vertices=Array.from({length:pos.length/3},(_,i)=>[pos[i*3],pos[i*3+1],pos[i*3+2]]);
 return gpu(mesh(vertices,Array.from(faces)));
};
window.__qa94={
 async load(){
  const m=await(await fetch('/research/integrated83-0930/integrated83-manifest.json')).json();
  if(m.angle!==83||m.plane!==90||m.side!=='left')throw Error('scope');
  const [p,f,d]=await Promise.all([qa94Raw(m.upper.coordinates),qa94Raw(m.upper.indices),qa94Raw(m.lat.delta)]);
  const up=new Float32Array(p),uf=new Uint16Array(f),delta=new Uint32Array(d);
  if(up.length!==m.upper.vertices*3||uf.length!==m.upper.faces*3||delta.length!==m.lat.changed*4)throw Error('shape');
  __qa83.config(83,315,0,0,0,'opaque',true,true);v572Moving=false;v572Pending=false;render();gl.finish();
  let stock={},boneError=0;
  for(const spec of V60_ALL){const mm0=v58Meshes.get(spec.id),f=v73MuscleState(spec,mm0,'left');const pos=MuscleDeformation.deform(f);const h=await qa94RawHash(pos);stock[spec.id]=h;if(h!==m.sourceStock[spec.id])throw Error('ordinary original source mismatch '+spec.id+' '+h)}
  for(const k of Object.keys(m.bones)){const b=v58Anchor(k);for(const a of ['p','q','rest'])for(let i=0;i<b[a].length;i++)boneError=Math.max(boneError,Math.abs(b[a][i]-m.bones[k][a][i]))}
  if(boneError>1e-9)throw Error('actual rig mismatch '+boneError);
  const spec=V60_ALL.find(s=>s.id==='v59Lat'),f0=v73MuscleState(spec,v58Meshes.get(spec.id),'left'),base=MuscleDeformation.deform(f0),lat=new Float32Array(base),u=new Uint32Array(lat.buffer);
  for(let i=0;i<delta.length;i+=4){let v=delta[i];if(v>=m.lat.vertices)throw Error('lat vertex');u[v*3]=delta[i+1];u[v*3+1]=delta[i+2];u[v*3+2]=delta[i+3]}
  if(await qa94RawHash(base)!==m.lat.sourceSHA||await qa94RawHash(lat)!==m.lat.candidateSHA)throw Error('lat exact source candidate mismatch');
  qa94Data={m,stock,up:qa94Geometry(up,uf),l0:qa94Geometry(base,f0.binding.faces),lat:qa94Geometry(lat,f0.binding.faces),proof:{sourceStock:stock,boneError,upperSHA:await qa94RawHash(up),upperFaceSHA:await qa94RawHash(uf),latSHA:await qa94RawHash(lat),changedLat:m.lat.changed}};
  return qa94Data.proof;
 },
 set(mode,yaw,highlight=null){
  if(!qa94Data||!['stock','latCPU','upper','lat','both'].includes(mode))throw Error('variant');
  qa94Mode=mode;const c=qa94Data.m.views.find(x=>x.yaw===yaw).camera;state.yaw=c.yaw;state.pitch=c.pitch;state.zoom=c.zoom;state.target=c.target.slice();
  highlightOnly=false;highlightState={ids:new Set(highlight?[highlight]:[]),side:'left',dim:true};qa94Drawn={};v572Moving=false;v572Pending=false;render();gl.finish();
 },
 status(){return {mode:qa94Mode,drawn:{...qa94Drawn},camera:{yaw:state.yaw,pitch:state.pitch,zoom:state.zoom,target:state.target.slice()},angle:settings.elev,plane:settings.plane,side:v56Side,visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id),torso:v57State.parts.length,head:v73HeadParts.size,neck:v73NeckMuscles.size,glError:gl.getError()}}
};
const qa94OriginalDraw=v73DrawMuscle;
v73DrawMuscle=function(spec,m){
 if(qa94Data&&v56DrawMirror&&settings.elev===83&&settings.plane===90&&v73NeckAngleValue()===0){
  let g=null;
  if(spec.id==='v59TrapUpper'&&['upper','both'].includes(qa94Mode))g=qa94Data.up;
  if(spec.id==='v59Lat'&&['lat','both'].includes(qa94Mode))g=qa94Data.lat;
  if(spec.id==='v59Lat'&&qa94Mode==='latCPU')g=qa94Data.l0;
  if(g){qa94Drawn[spec.id]=(qa94Drawn[spec.id]||0)+1;gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);return true}
 }
 return qa94OriginalDraw(spec,m)
};
