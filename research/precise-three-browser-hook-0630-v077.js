// Research-only exact high-angle three-muscle intervention; no ordinary file changes.
// Source chart is limited to 87.53125–90°, plane90, neutral axial, synchronized scapula, neck neutral.
const qa63OriginalDraw=v73DrawMuscle;
const qa63Data=new Map();let qa63Mode='stock',qa63Manifest=null,qa63Log=[],qa63Frames=[],qa63Last={},qa63Bones={},qa63Errs=[],qa63Measure=false;
const qa63Hash=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
async function qa63Buffer(row){
 const r=await fetch('/charts/'+row.file);if(!r.ok)throw Error('chart missing '+row.file);const b=await r.arrayBuffer();if(b.byteLength!==row.bytes||await qa63Hash(b)!==row.sha256)throw Error('chart SHA '+row.file);return b;
}
async function qa63Load(){
 qa63Manifest=await(await fetch('/charts/manifest.json')).json();const before=performance.now();
 await Promise.all(Object.entries(qa63Manifest.source).map(async([id,row])=>{const [p,f]=await Promise.all([qa63Buffer(row.positions),qa63Buffer(row.faces)]);const n=row.vertices;qa63Data.set(id,{...row,positions:new Float32Array(p),faces:new Uint16Array(f),xyz:new Float64Array(n*3),acc:new Float64Array(n*3),vf:new Float32Array(n*3),nf:new Float32Array(n*3),g:null,lastA:null,lastMode:null})}));
 return {ms:performance.now()-before,bytes:[...qa63Data.values()].reduce((s,d)=>s+d.positions.byteLength+d.faces.byteLength,0),ids:[...qa63Data.keys()].sort()};
}
function qa63Guard(){
 const e=settings.elev;
 return qa63Mode!=='stock'&&v56DrawMirror&&settings.sync&&settings.plane===90&&settings.axial===0&&v73NeckAngleValue()===0&&e>=87.53125&&e<=90;
}
function qa63Pose(d,e){
 const n=d.xyz.length,a=d.angles,hi=a.findIndex(x=>x>=e);if(hi<0)throw Error('outside chart');let lo=hi;
 if(a[hi]!==e)lo=hi-1;if(lo<0)throw Error('outside chart lower');
 const t=lo===hi?0:(e-a[lo])/(a[hi]-a[lo]),l=lo*n,h=hi*n,p=d.positions,q=d.xyz;
 if(lo===hi){q.set(p.subarray(l,l+n));return {lo,hi,t}}
 for(let j=0;j<n;j++)q[j]=p[l+j]+(p[h+j]-p[l+j])*t;
 return {lo,hi,t};
}
function qa63FastGeometry(d){
 const p=d.xyz,acc=d.acc,f=d.faces,v=d.vf,n=d.nf;acc.fill(0);
 let low=[Infinity,Infinity,Infinity],high=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<p.length;i+=3){for(let k=0;k<3;k++){let x=p[i+k];v[i+k]=x;low[k]=Math.min(low[k],x);high[k]=Math.max(high[k],x)}}
 for(let k=0;k<f.length;k+=3){
  const a=f[k]*3,b=f[k+1]*3,c=f[k+2]*3,ux=p[b]-p[a],uy=p[b+1]-p[a+1],uz=p[b+2]-p[a+2],vx=p[c]-p[a],vy=p[c+1]-p[a+1],vz=p[c+2]-p[a+2];
  const x=uy*vz-uz*vy,y=uz*vx-ux*vz,z=ux*vy-uy*vx;
  acc[a]+=x;acc[a+1]+=y;acc[a+2]+=z;acc[b]+=x;acc[b+1]+=y;acc[b+2]+=z;acc[c]+=x;acc[c+1]+=y;acc[c+2]+=z;
 }
 for(let i=0;i<p.length;i+=3){const x=acc[i],y=acc[i+1],z=acc[i+2],l=Math.hypot(x,y,z)||1,r=1/l;n[i]=x*r;n[i+1]=y*r;n[i+2]=z*r}
 if(!d.g){
  d.g={vbo:gl.createBuffer(),nbo:gl.createBuffer(),ibo:gl.createBuffer(),count:f.length,indexType:gl.UNSIGNED_SHORT,box:[low,high]};
  gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,d.g.ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,f,gl.STATIC_DRAW);
 }
 d.g.box=[low,high];gl.bindBuffer(gl.ARRAY_BUFFER,d.g.vbo);gl.bufferData(gl.ARRAY_BUFFER,v,gl.DYNAMIC_DRAW);gl.bindBuffer(gl.ARRAY_BUFFER,d.g.nbo);gl.bufferData(gl.ARRAY_BUFFER,n,gl.DYNAMIC_DRAW);return d.g;
}
function qa63BaseGeometry(d){
 const p=d.xyz;
 const points=Array.from({length:p.length/3},(_,i)=>[p[i*3],p[i*3+1],p[i*3+2]]);
 return gpu(mesh(points,Array.from(d.faces)));
}
function qa63Delete(g){if(g){gl.deleteBuffer(g.vbo);gl.deleteBuffer(g.nbo);gl.deleteBuffer(g.ibo)}}
function qa63BoneCheck(e){
 const reference=qa63Manifest?.bones?.[String(e)];if(!reference)return {exactKnot:false};
 let max=0;for(const id of ['clavicle','scapula','humerus']){const actual=v58Anchor(id),exp=reference[id];for(const k of ['q','p','rest'])for(let i=0;i<exp[k].length;i++)max=Math.max(max,Math.abs(actual[k][i]-exp[k][i]));}
 return {exactKnot:true,maxDeviation:max};
}
v73DrawMuscle=function(spec,m){
 const d=qa63Data.get(spec.id);if(!d||!qa63Guard())return qa63OriginalDraw(spec,m);
 const e=settings.elev,t=performance.now();const check=qa63BoneCheck(e);
 if(check.exactKnot&&check.maxDeviation>1e-9){qa63Errs.push({id:spec.id,e,check});return qa63OriginalDraw(spec,m)}
 let g,interp,geometryMs=0,cache=false;
 if(d.lastA===e&&d.lastMode===qa63Mode&&d.current){g=d.current;cache=true;interp=d.lastInterp}
 else{
  const before=performance.now();interp=qa63Pose(d,e);
  if(qa63Mode==='base'){qa63Delete(d.base);d.base=qa63BaseGeometry(d);g=d.base}else g=qa63FastGeometry(d);
  geometryMs=performance.now()-before;d.lastA=e;d.lastMode=qa63Mode;d.current=g;d.lastInterp=interp;
 }
 gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);
 const row={id:spec.id,e,mode:qa63Mode,interp,geometryMs,elapsed:performance.now()-t,cache,check};qa63Last[spec.id]=row;
 if(qa63Measure)qa63Log.push(row);return true;
};
const qa63OriginalScene=drawScene;drawScene=function(){qa63Last={};const s=performance.now();qa63OriginalScene();if(qa63Measure)qa63Frames.push({at:performance.now(),elapsed:performance.now()-s,requested:Number($('elev').value),active:settings.elev,plane:settings.plane,moving:v572Moving,rows:Object.values(qa63Last)})};
function qa63SetPose(e){
 v56ChooseSide('left');$('v56Both').checked=true;$('cameraAuto').checked=false;$('v62Mode').value='common';$('plane').step='any';$('elev').step='any';$('plane').value='90';$('elev').value=String(e);$('axial').value='0';$('elbow').value='0';$('pronation').value='0';$('sync').checked=true;state.yaw=225*Math.PI/180;state.pitch=.10;update();request();
}
function qa63Reset(mode){
 qa63Mode=mode;qa63Log=[];qa63Frames=[];qa63Errs=[];for(const d of qa63Data.values()){d.lastA=null;d.lastMode=null;d.current=null}
 request();
}
function qa63Capture(){
 render();gl.finish();const raw=new Uint8Array(canvas.width*canvas.height*4);gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,raw);const err=gl.getError();
 return {raw,err,png:canvas.toDataURL('image/png'),last:{...qa63Last}};
}
async function qa63Read(){
 const {raw,err,png,last}=qa63Capture();const rows={};
 for(const [id,d] of qa63Data){
  if(!last[id]||!d.current)continue;
  const g=d.current;let h=[];
  for(const [target,buffer] of [[gl.ARRAY_BUFFER,g.vbo],[gl.ARRAY_BUFFER,g.nbo],[gl.ELEMENT_ARRAY_BUFFER,g.ibo]]){
   gl.bindBuffer(target,buffer);const x=new Uint8Array(gl.getBufferParameter(target,gl.BUFFER_SIZE));gl.getBufferSubData(target,0,x);h.push({bytes:x.length,sha:await qa63Hash(x)});
  }
  rows[id]={hashes:h,box:g.box,...last[id]};
 }
 return {rows,pixelSHA:await qa63Hash(raw),w:canvas.width,h:canvas.height,png,err,glError:gl.getError(),bones:qa63BoneCheck(settings.elev),state:{e:settings.elev,plane:settings.plane,axial:settings.axial,visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id),torso:v57VisibleTorso().length,auto:$('cameraAuto').checked,left:v56Side,highlight:highlightState?.ids?[...highlightState.ids]:null},errors:qa63Errs.slice()};
}
window.__qa63={load:qa63Load,pose:qa63SetPose,mode:qa63Reset,read:qa63Read,measure(x){qa63Measure=x;qa63Log=[];qa63Frames=[]},logs(){return {rows:qa63Log,frames:qa63Frames,errors:qa63Errs}},state(){return {software:SOFTWARE,webgl2:typeof gl.getBufferSubData==='function',e:settings.elev,side:v56Side,plane:settings.plane,requested:Number($('elev').value),moving:v572Moving,last:qa63Last,loaded:v58Meshes.size,torso:v57VisibleTorso().length,errors:qa63Errs}},cam(yaw){state.yaw=yaw*Math.PI/180;request()},prep(){
 const viewer=$('viewer'),r=viewer.getBoundingClientRect();return {r:{x:r.x,y:r.y,w:r.width,h:r.height},points:posPoints,grab:grabMode,edge:document.body.classList.contains('edge-ui')};
}};
