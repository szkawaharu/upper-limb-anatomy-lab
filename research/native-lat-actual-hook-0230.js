// Research-only native field in ordinary app draw path. No production edits.
let qa0230Runtime=null,qa0230Data=null,qa0230Mode='stock',qa0230Rows=[],qa0230Ref=null,qa0230RefKey=null;
let qa0230Calls={alloc:0,data:0,sub:0},qa0230LastMS=0;
function qa0230BufferBytes(g,k,n){
 const target=k==='ibo'?gl.ELEMENT_ARRAY_BUFFER:gl.ARRAY_BUFFER;gl.bindBuffer(target,g[k]);const bytes=new Uint8Array(n);gl.getBufferSubData(target,0,bytes);if(gl.getError()!==gl.NO_ERROR)throw Error('GPU readback error '+k);return bytes;
}
async function qa0230Load(){
 const m=await(await fetch('./payload/field-manifest.json')).json(),read=async k=>{const f=m.files[k],r=await fetch('./payload/field-'+f.file);if(!r.ok)throw Error('missing '+k);const b=await r.arrayBuffer();if(await sha1730(b)!==f.sha256)throw Error('field hash mismatch '+k);const C={'<f8':Float64Array,'<f4':Float32Array,'<u4':Uint32Array}[f.dtype];return new C(b)};
 const d={bones90:m.bones90,bulkOffset:m.bulkOffset};await Promise.all(['Y','W','X','pins','owners','sourceIndex','sourceFloat32','faces','bulk'].map(async k=>{d[k]=await read(k)}));
 await Promise.all(['D','r3','e2','e3','r4','e87','r5','r6','r8'].map(async k=>{d[k]={index:await read(k+'_index')};for(const s of ['static','velocity'])if(m.files[k+'_'+s])d[k][s]=await read(k+'_'+s)}));
 d.expectedBones=await(await fetch('./payload/field-expected-bones.json')).json();const {NativeLatGpuField}=await import('./payload/native-lat-gpu-0230.mjs');
 if(SOFTWARE||typeof gl.getBufferSubData!=='function')throw Error('actual WebGL2 required for readback');
 qa0230Data=d;qa0230Runtime=new NativeLatGpuField(gl,d);
 return {fields:Object.keys(m.files).length,rigs:Object.keys(d.expectedBones).length,faces:d.faces.length/3,vertices:d.sourceFloat32.length/3,backend:gl.getParameter(gl.VERSION)};
}
function qa0230Pose(){
 const p=v56ReadPose();return {...p,side:v56Side,mirror:v56DrawMirror,sync:settings.sync&& !Object.entries(p).some(([k,v])=>!['elev','plane'].includes(k)&&(typeof v==='boolean'?v:Number(v)!==0))};
}
function qa0230Update(b,a,p){
 const old={createBuffer:gl.createBuffer,bufferData:gl.bufferData,bufferSubData:gl.bufferSubData};
 for(const [name,key] of [['createBuffer','alloc'],['bufferData','data'],['bufferSubData','sub']])gl[name]=function(...args){qa0230Calls[key]++;return old[name].apply(this,args)};
 const t=performance.now();try{return qa0230Runtime.update(b,a,p)}finally{qa0230LastMS=performance.now()-t;for(const k of Object.keys(old))gl[k]=old[k]}
}
function qa0230RefMesh(a){
 const key=String(a);if(qa0230RefKey===key&&qa0230Ref)return qa0230Ref;
 if(qa0230Ref)for(const k of ['vbo','nbo','ibo'])gl.deleteBuffer(qa0230Ref[k]);
 const p=qa0230Runtime.last.f32,points=Array.from({length:p.length/3},(_,i)=>[p[i*3],p[i*3+1],p[i*3+2]]);
 qa0230Ref=gpu(mesh(points,Array.from(qa0230Data.faces)));qa0230RefKey=key;return qa0230Ref;
}
const qa0230PriorDraw=v73DrawMuscle;
v73DrawMuscle=function(spec,m){
 if(spec.id==='v59Lat'&&v56Side==='right'&&!v56DrawMirror&&qa0230Runtime&&qa0230Mode!=='stock'){
  const p=qa0230Pose(),bones=qa2230Bones(),d=qa0230Data,expected=d.expectedBones[String(p.elev)];
  const clav=expected&&Object.keys(expected.clavicle).every(k=>expected.clavicle[k].every((v,i)=>Math.abs(v-bones.clavicle[k][i])<=1e-12));
  const g=qa0230Update(bones,p.elev,{...p,sync:p.sync&&!!clav});
  if(g){const draw=qa0230Mode==='reference'?qa0230RefMesh(p.elev):g;
   gl.useProgram(program);drawPart(draw,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qa0230Rows.push({angle:p.elev,mode:qa0230Mode,count:draw.count,ms:qa0230LastMS,calls:{...qa0230Calls}});return true}
  qa0230Rows.push({angle:p.elev,mode:'guard-rejected',ready:qa0230Runtime.ready});
 }
 return qa0230PriorDraw(spec,m)
};
window.__qa0230={
 load:qa0230Load,
 init(view='oblique315'){
  qa0230Mode='stock';__qa2330.setup(87,view);$('elev').step='any';if(view==='oblique315'){state.yaw=315*Math.PI/180;state.target=[.67,1.48,.10];state.zoom=2.20}if(view==='right-lateral'){state.yaw=Math.PI/2;state.target=[.78,1.22,.05];state.zoom=2.4}if(view==='right-oblique'){state.yaw=Math.PI/4;state.target=[.67,1.36,.1];state.zoom=2.4}
  $('sync').checked=true;update();return {pose:qa0230Pose(),camera:__qa2330.camera()};
 },
 async frame(angle,mode='native',tint=false,plane=90){
  qa0230Mode=mode;qa0230Rows=[];$('elev').value=String(angle);$('plane').value=String(plane);update();
  const c=await __qa2330.capture(tint);const draws=qa0230Rows.slice(),calls={...qa0230Calls};
  c.draws=draws;c.calls=calls;c.runtimeReady=qa0230Runtime.ready;c.backend=gl.getParameter(gl.VERSION);
  if(mode!=='stock'&&qa0230Runtime.ready){
   const g=qa0230Runtime.mesh,d=qa0230Data,raw=qa0230Runtime.last.f32,n=qa0230Runtime.ns.normals;
   c.gpu={position:await sha1730(qa0230BufferBytes(g,'vbo',raw.byteLength)),normal:await sha1730(qa0230BufferBytes(g,'nbo',n.byteLength)),index:await sha1730(qa0230BufferBytes(g,'ibo',d.faces.byteLength)),typedPosition:await sha1730(raw),typedNormal:await sha1730(n),typedIndex:await sha1730(d.faces)};
   if(mode==='reference'){
    c.reference={position:await sha1730(qa0230BufferBytes(qa0230Ref,'vbo',raw.byteLength)),normal:await sha1730(qa0230BufferBytes(qa0230Ref,'nbo',n.byteLength)),index:await sha1730(qa0230BufferBytes(qa0230Ref,'ibo',d.faces.byteLength))};
   }
  }
  return c
 }
};
