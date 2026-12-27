/* Research-only exact CPU mesh accumulation and packing. No product mutation. */
const qa83OriginalMesh=mesh,qa83OriginalGpu=gpu;
let qa83Mode='base',qa83Totals,qa83Rows=[],qa83Last;
function qa83Reset(){qa83Totals={meshCalls:0,meshVertices:0,meshFaces:0,meshMs:0,gpuCalls:0,gpuVertices:0,gpuBytes:0,gpuMs:0,verifiedMesh:0,verifiedGpu:0,verifyNormals:0,verifyBytes:0,fallback:0};}
qa83Reset();
function qa83FastMesh(vertices,faces){
 const N=vertices.length,normals=new Array(N);
 for(let i=0;i<N;i++)normals[i]=[0,0,0];
 for(let i=0;i<faces.length;i+=3){
  const ia=faces[i],ib=faces[i+1],ic=faces[i+2],a=vertices[ia],b=vertices[ib],c=vertices[ic];
  const ux=b[0]-a[0],uy=b[1]-a[1],uz=b[2]-a[2],vx=c[0]-a[0],vy=c[1]-a[1],vz=c[2]-a[2];
  const x=uy*vz-uz*vy,y=uz*vx-ux*vz,z=ux*vy-uy*vx;
  // Exact original a,b,c update order, including repeated vertex indices.
  let t=normals[ia];t[0]+=x;t[1]+=y;t[2]+=z;
  t=normals[ib];t[0]+=x;t[1]+=y;t[2]+=z;
  t=normals[ic];t[0]+=x;t[1]+=y;t[2]+=z;
 }
 for(let i=0;i<N;i++){const n=normals[i],k=1/(Math.hypot(...n)||1);n[0]*=k;n[1]*=k;n[2]*=k}
 return {vertices,faces,normals};
}
function qa83Pack(m){
 const N=m.vertices.length,v=new Float32Array(N*3),n=new Float32Array(N*3),lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<N;i++){
  const p=m.vertices[i],q=m.normals[i],j=i*3;
  if(p.length!==3||q.length!==3||!Array.isArray(p)||!Array.isArray(q))return null;
  for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],p[k]);hi[k]=Math.max(hi[k],p[k]);v[j+k]=p[k];n[j+k]=q[k];}
 }
 return {v,n,box:[lo,hi],long:N>65535,f:N>65535?new Uint32Array(m.faces):new Uint16Array(m.faces)};
}
function qa83EqualBits(a,b){
 if(a.byteLength!==b.byteLength)throw Error('packing length mismatch');
 const x=new Uint8Array(a.buffer,a.byteOffset,a.byteLength),y=new Uint8Array(b.buffer,b.byteOffset,b.byteLength);
 for(let i=0;i<x.length;i++)if(x[i]!==y[i])throw Error('packing byte mismatch '+i);
}
function qa83FastGpu(m,verify){
 if(SOFTWARE)return qa83OriginalGpu(m);
 const p=qa83Pack(m);if(!p){qa83Totals.fallback++;return qa83OriginalGpu(m)}
 if(verify){
  const v=new Float32Array(m.vertices.flat()),n=new Float32Array(m.normals.flat()),f=p.long?new Uint32Array(m.faces):new Uint16Array(m.faces);
  qa83EqualBits(v,p.v);qa83EqualBits(n,p.n);qa83EqualBits(f,p.f);
  const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];for(const x of m.vertices)for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],x[k]);hi[k]=Math.max(hi[k],x[k])}
  for(let k=0;k<3;k++)if(!Object.is(lo[k],p.box[0][k])||!Object.is(hi[k],p.box[1][k]))throw Error('bounds changed');
  qa83Totals.verifiedGpu++;qa83Totals.verifyBytes+=p.v.byteLength+p.n.byteLength+p.f.byteLength;
 }
 const vbo=gl.createBuffer(),nbo=gl.createBuffer(),ibo=gl.createBuffer();
 if(p.long&&!gl.getExtension('OES_element_index_uint'))throw Error('この端末では大きな骨格メッシュ用の32bitインデックスが使えません');
 gl.bindBuffer(gl.ARRAY_BUFFER,vbo);gl.bufferData(gl.ARRAY_BUFFER,p.v,gl.STATIC_DRAW);
 gl.bindBuffer(gl.ARRAY_BUFFER,nbo);gl.bufferData(gl.ARRAY_BUFFER,p.n,gl.STATIC_DRAW);
 gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,p.f,gl.STATIC_DRAW);
 return {vbo,nbo,ibo,count:m.faces.length,box:p.box,indexType:p.long?gl.UNSIGNED_INT:gl.UNSIGNED_SHORT};
}
mesh=function(vertices,faces){
 const t=performance.now();let out;
 if(qa83Mode==='base')out=qa83OriginalMesh(vertices,faces);
 else{
  out=qa83FastMesh(vertices,faces);
  if(qa83Mode==='verify'){
   const a=qa83OriginalMesh(vertices,faces);if(a.vertices!==out.vertices||a.faces!==out.faces)throw Error('mesh topology changed');
   for(let i=0;i<a.normals.length;i++)for(let k=0;k<3;k++)if(!Object.is(a.normals[i][k],out.normals[i][k]))throw Error('double normal mismatch '+i+','+k);
   qa83Totals.verifiedMesh++;qa83Totals.verifyNormals+=3*a.normals.length;
  }
 }
 qa83Totals.meshMs+=performance.now()-t;qa83Totals.meshCalls++;qa83Totals.meshVertices+=vertices.length;qa83Totals.meshFaces+=faces.length/3;return out;
};
gpu=function(m){
 const t=performance.now(),g=qa83Mode==='base'?qa83OriginalGpu(m):qa83FastGpu(m,qa83Mode==='verify');
 qa83Totals.gpuMs+=performance.now()-t;qa83Totals.gpuCalls++;qa83Totals.gpuVertices+=m.vertices.length;qa83Totals.gpuBytes+=m.vertices.length*24+m.faces.length*(m.vertices.length>65535?4:2);return g;
};
const qa83OldRender=render;render=function(){const t=performance.now();const out=qa83OldRender();qa83Last={ms:performance.now()-t,angle:settings.elev,requested:Number($('elev').value),moving:v572Moving,mode:qa83Mode};qa83Rows.push(qa83Last);if(qa83Rows.length>200)qa83Rows.shift();return out};
window.__qa83={
 mode(m){if(!['base','fast','verify'].includes(m))throw Error('mode');qa83Mode=m;qa83Reset();qa83Rows=[]},
 config(e,yaw=225,elbow=0,pronation=0,neck=0,scap='opaque',both=true,head=true){
  if(v56Side!=='left')v56ChooseSide('left');$('v56Back').checked=true;for(const m of V60_ALL)$(m.id).checked=true;
  $('elev').value=String(e);$('plane').value='90';$('axial').value='0';$('elbow').value=String(elbow);$('pronation').value=String(pronation);
  $('scapulaDisplay').value=scap;$('v56Both').checked=both;$('rib').checked=true;$('v73HeadVisible').checked=head;v73SetNeck(neck);
  disableCameraAuto();state.yaw=yaw*Math.PI/180;state.pitch=.12;state.target=[0,1.4,0];state.zoom=3.6;v572FinishInteraction();update();request();
 },
 async capture(){
  gl.finish();const start=performance.now();render();const js=performance.now()-start;gl.finish();const finish=performance.now()-start;
  const raw=new Uint8Array(canvas.width*canvas.height*4);gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,raw);const err=gl.getError(),png=canvas.toDataURL('image/png');
  const sha=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',raw)),v=>v.toString(16).padStart(2,'0')).join('');
  return {sha,err,w:canvas.width,h:canvas.height,png,js,finish,totals:{...qa83Totals},rows:qa83Rows.slice(),...this.status()};
 },
 status(){return {software:SOFTWARE,webgl2:typeof gl.getBufferSubData==='function',attributes:gl.getContextAttributes(),pose:settings.elev,requested:Number($('elev').value),elbow:settings.elbow,pronation:settings.pronation,neck:v73NeckAngleValue(),moving:v572Moving,auto:$('cameraAuto').checked,last:qa83Last,head:v73HeadParts.size,neckParts:v73NeckMuscles.size,torso:v57State.parts.length,visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id),totals:{...qa83Totals}}}
};
