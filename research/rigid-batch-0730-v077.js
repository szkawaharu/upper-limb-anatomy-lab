// Research only: concatenate adjacent opaque rigid mesh submissions using the
// exact original position/normal Float32 bits and identical triangle order.
// No shader, depth, camera, quality, source or other body geometry changes.
const qa74Raw=new WeakMap(),qa74ObjectId=new WeakMap();let qa74Next=0,qa74Mode='off',qa74Bytes=0,qa74RetainedBytes=0,qa74Last={},qa74Rows=[];
const qa74Cache=new Map(),qa74Max=32*1024*1024;
function qa74Retain(g,m){
 if(SOFTWARE)return g;
 const v=new Float32Array(m.vertices.flat()),n=new Float32Array(m.normals.flat()),f=new Uint32Array(m.faces);
 if(!v.length||v.length!==n.length||f.some(x=>x>=v.length/3))throw Error('batch exact source shape');
 qa74Raw.set(g,{v,n,f});qa74ObjectId.set(g,++qa74Next);qa74RetainedBytes+=v.byteLength+n.byteLength+f.byteLength;return g;
}
function qa74Delete(x){for(const k of ['vbo','nbo','ibo'])gl.deleteBuffer(x.g[k]);qa74Bytes-=x.bytes}
function qa74Clear(){for(const x of qa74Cache.values())qa74Delete(x);qa74Cache.clear()}
function qa74Batch(batch){
 if(batch.length===1)return batch[0].g;
 const key=batch.map(x=>qa74ObjectId.get(x.g)).join(',');let item=qa74Cache.get(key);
 if(item){qa74Cache.delete(key);qa74Cache.set(key,item);qa74Last.hits++;return item.g}
 let nv=0,ni=0;for(const x of batch){const m=qa74Raw.get(x.g);nv+=m.v.length/3;ni+=m.f.length}
 const v=new Float32Array(nv*3),n=new Float32Array(nv*3),long=nv>65535;
 if(long&&!gl.getExtension('OES_element_index_uint'))return null;
 const f=long?new Uint32Array(ni):new Uint16Array(ni);let a=0,b=0;const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(const x of batch){const m=qa74Raw.get(x.g);v.set(m.v,a*3);n.set(m.n,a*3);for(let k=0;k<m.f.length;k++)f[b+k]=m.f[k]+a;for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],x.g.box[0][k]);hi[k]=Math.max(hi[k],x.g.box[1][k])}a+=m.v.length/3;b+=m.f.length;}
 // Independently verify every source bit and index order before actual GPU submission.
 let ai=0,bi=0;const vb=new Uint32Array(v.buffer),nb=new Uint32Array(n.buffer);
 for(const x of batch){const m=qa74Raw.get(x.g),mv=new Uint32Array(m.v.buffer),mn=new Uint32Array(m.n.buffer);for(let k=0;k<mv.length;k++)if(vb[ai*3+k]!==mv[k]||nb[ai*3+k]!==mn[k])throw Error('batch altered source bits');for(let k=0;k<m.f.length;k++)if(f[bi+k]!==m.f[k]+ai)throw Error('batch altered index order');ai+=m.v.length/3;bi+=m.f.length;}
 const bytes=v.byteLength+n.byteLength+f.byteLength;if(bytes>qa74Max)return null;while(qa74Bytes+bytes>qa74Max&&qa74Cache.size){const k=qa74Cache.keys().next().value;qa74Delete(qa74Cache.get(k));qa74Cache.delete(k)}
 const g={vbo:gl.createBuffer(),nbo:gl.createBuffer(),ibo:gl.createBuffer(),count:ni,indexType:long?gl.UNSIGNED_INT:gl.UNSIGNED_SHORT,box:[lo,hi]};
 if(!g.vbo||!g.nbo||!g.ibo){for(const k of ['vbo','nbo','ibo'])if(g[k])gl.deleteBuffer(g[k]);return null;}
 gl.bindBuffer(gl.ARRAY_BUFFER,g.vbo);gl.bufferData(gl.ARRAY_BUFFER,v,gl.STATIC_DRAW);gl.bindBuffer(gl.ARRAY_BUFFER,g.nbo);gl.bufferData(gl.ARRAY_BUFFER,n,gl.STATIC_DRAW);gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,g.ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,f,gl.STATIC_DRAW);
 qa74Cache.set(key,{g,bytes});qa74Bytes+=bytes;qa74Last.misses++;qa74Last.verifiedVertices+=nv;qa74Last.verifiedIndices+=ni;return g;
}
function qa74DrawList(rows,label){
 if(!qa74Last[label])qa74Last[label]={original:0,submitted:0,batches:0};
 const stat=qa74Last[label];stat.original+=rows.length;
 const plain=x=>{stat.submitted++;drawPart(x.g,x.q,x.p,x.color,1,0)};
 if(qa74Mode==='off'||SOFTWARE){for(const x of rows)plain(x);return}
 // grouping exact original args, retain the order of every triangle/part.
 let batch=[],key=null,nv=0;
 const flush=()=>{if(!batch.length)return;if(batch.length===1){plain(batch[0]);batch=[];nv=0;return}
  const g=qa74Batch(batch);if(!g)for(const x of batch)plain(x);else {const x=batch[0];stat.submitted++;stat.batches++;drawPart(g,x.q,x.p,x.color,1,0)}
  batch=[];nv=0};
 for(const x of rows){const raw=qa74Raw.get(x.g);if(!raw){flush();key=null;plain(x);continue}
  const k=JSON.stringify([x.q,x.p,x.color]);if(k!==key){flush();key=k}
  const n0=raw.v.length/3;
  // limit group size to uint16 if practical; preserve original ordering.
  if(nv+n0>65535&&batch.length)flush();
  batch.push(x);nv+=n0;
 }
 flush();
}
function qa74Torso(){qa74DrawList(v57VisibleTorso().map(({g,color,id})=>{const a=v73TorsoPose(id);return {g,q:a?.q||ID,p:a?sub(a.p,qr(a.q,a.rest)):OR,color}}),'torso')}
function qa74Skull(){const a=v73NeckPose.transforms.C0,q=a.q,p=sub(a.p,qr(a.q,a.rest));qa74DrawList([...v73HeadParts.values()].map(({g})=>({g,q,p,color:cBone})),'skull')}
const qa74OldScene=drawScene;
drawScene=function(){qa74Last={mode:qa74Mode,hits:0,misses:0,verifiedVertices:0,verifiedIndices:0,angle:settings.elev,moving:v572Moving};const t=performance.now();try{return qa74OldScene()}finally{qa74Last.jsMs=performance.now()-t;qa74Last.cacheBytes=qa74Bytes;qa74Last.retainedBytes=qa74RetainedBytes;qa74Rows.push(qa74Last);if(qa74Rows.length>200)qa74Rows.shift()}};
window.__qa74={
 mode(m){if(!['off','batch'].includes(m))throw Error('mode');qa74Mode=m;qa74Rows=[]},
 clear:qa74Clear,
 config(e,yaw=225,neck=0,scap='opaque',both=true,rib=true,head=true,layer='all'){
  $('v56Back').checked=true;for(const m of V60_ALL)$(m.id).checked=true;__qa63.pose(e);state.yaw=yaw*Math.PI/180;$('scapulaDisplay').value=scap;$('v56Both').checked=both;$('rib').checked=rib;$('v73HeadVisible').checked=head;$('v57TorsoLayer').value=layer;v73SetNeck(neck);update();v572FinishInteraction();request();
 },
 async capture(){
  gl.finish();const t=performance.now();render();const js=performance.now()-t;gl.finish();const finish=performance.now()-t;const raw=new Uint8Array(canvas.width*canvas.height*4);gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,raw);const err=gl.getError(),row=qa74Last;
  return {js,finish,err,sha:await qa63Hash(raw),w:canvas.width,h:canvas.height,angle:settings.elev,neck:v73NeckAngleValue(),both:$('v56Both').checked,rib:settings.rib,scapula:settings.scapulaDisplay,head:$('v73HeadVisible').checked,layer:$('v57TorsoLayer').value,visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id),torso:v57VisibleTorso().length,row,png:canvas.toDataURL('image/png')};
 },
 status(){return {software:SOFTWARE,webgl2:typeof gl.getBufferSubData==='function',attributes:gl.getContextAttributes(),pose:settings.elev,requested:Number($('elev').value),moving:v572Moving,auto:$('cameraAuto').checked,head:v73HeadParts.size,neck:v73NeckMuscles.size,torso:v57State.parts.length,retainedBytes:qa74RetainedBytes,retainedTorso:v57State.parts.filter(x=>qa74Raw.has(x.g)).length,retainedSkull:[...v73HeadParts.values()].filter(x=>qa74Raw.has(x.g)).length}}
};
