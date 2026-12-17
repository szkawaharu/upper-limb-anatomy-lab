/* Test-only split position path for the closed upper-trapezius pilot. */
const __precisionOrigin=__RING_PRECISION_ORIGIN__;
const __positionPath='local-split-webgl1-separate-projection';
const __splitLocations={};
let __splitProgram=null, __splitLatest=null;
const __splitCache=new Map();
const __splitVertexSource=`precision highp float;
attribute vec3 precisionHigh;
attribute vec3 precisionLow;
attribute vec3 normal;
uniform mat4 precisionLinear;
uniform vec3 precisionWorldOrigin;
uniform vec4 precisionClipOriginHigh;
uniform vec4 precisionClipOriginLow;
varying vec3 N;
varying vec3 W;
void main(){
 N=normalize(normal);
 // W is used only for the existing fragment shader's surface grain.
 W=precisionWorldOrigin+(precisionHigh+precisionLow);
 vec4 hi=precisionLinear*vec4(precisionHigh,0.0);
 vec4 lo=precisionLinear*vec4(precisionLow,0.0);
 vec4 sum=hi+precisionClipOriginHigh;
 vec4 fromBase=sum-hi;
 vec4 residual=(hi-(sum-fromBase))+(precisionClipOriginHigh-fromBase);
 // Do not round positionHigh + positionLow in world space before projection.
 gl_Position=sum+(residual+precisionClipOriginLow+lo);
}`;
function __splitSetup(){
 if(__splitProgram)return;
 const vs=shader(gl.VERTEX_SHADER,__splitVertexSource),fs=shader(gl.FRAGMENT_SHADER,shaderFS);
 const q=gl.createProgram();
 gl.attachShader(q,vs);gl.attachShader(q,fs);gl.linkProgram(q);
 if(!gl.getProgramParameter(q,gl.LINK_STATUS))throw Error('split position program link: '+gl.getProgramInfoLog(q));
 gl.deleteShader(vs);gl.deleteShader(fs);
 for(const n of ['precisionHigh','precisionLow','normal']){
  __splitLocations[n]=gl.getAttribLocation(q,n);
  if(__splitLocations[n]<0)throw Error('split position attribute inactive: '+n);
 }
 for(const n of ['precisionLinear','precisionWorldOrigin','precisionClipOriginHigh','precisionClipOriginLow','kind','color','opacity']){
  __splitLocations[n]=gl.getUniformLocation(q,n);
  if(__splitLocations[n]===null)throw Error('split position uniform inactive: '+n);
 }
 __splitProgram=q;
}
function __splitFloatPair(flat,origin){
 const high=new Float32Array(flat.length),low=new Float32Array(flat.length);
 for(let i=0;i<flat.length;i++){
  const x=flat[i]-origin[i%3];high[i]=Math.fround(x);low[i]=Math.fround(x-high[i]);
 }
 return {high,low};
}
function __splitBind(loc,buf){
 gl.bindBuffer(gl.ARRAY_BUFFER,buf);
 gl.enableVertexAttribArray(loc);
 gl.vertexAttribPointer(loc,3,gl.FLOAT,false,0,0);
 const bound=gl.getVertexAttrib(loc,gl.VERTEX_ATTRIB_ARRAY_BUFFER_BINDING)===buf&&
   gl.getVertexAttrib(loc,gl.VERTEX_ATTRIB_ARRAY_TYPE)===gl.FLOAT&&
   gl.getVertexAttrib(loc,gl.VERTEX_ATTRIB_ARRAY_ENABLED)===true;
 return {bound,bytes:gl.getBufferParameter(gl.ARRAY_BUFFER,gl.BUFFER_SIZE)};
}
function __splitBuild(key){
 if(__splitCache.has(key))return __splitCache.get(key);
 const pts=__directionPoints(key),m=mesh(pts,__pilotData.faces[key.split(':')[0]]),g=gpu(m);
 const pack=__splitFloatPair(m.vertices.flat(),__precisionOrigin);
 function buffer(v){
  const p=gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER,p);gl.bufferData(gl.ARRAY_BUFFER,v,gl.STATIC_DRAW);
  if(gl.getBufferParameter(gl.ARRAY_BUFFER,gl.BUFFER_SIZE)!==v.byteLength)throw Error('position payload not allocated');
  return p;
 }
 // Keep previous mesh helper's normals and index order. Do not use its rounded position buffer in this path.
 const h=buffer(pack.high),l=buffer(pack.low);
 gl.deleteBuffer(g.vbo);
 const c={h,l,g,pack};__splitCache.set(key,c);return c;
}
function __splitDraw(key,color){
 __splitSetup();
 const oldProgram=gl.getParameter(gl.CURRENT_PROGRAM);
 if(oldProgram!==program)throw Error('unexpected draw program before split: ' + key);
 const {h,l,g,pack}=__splitBuild(key),n=__splitLocations;
 const originClip=[];
 for(let i=0;i<4;i++)originClip.push(pv[12+i]+pv[i]*__precisionOrigin[0]+pv[4+i]*__precisionOrigin[1]+pv[8+i]*__precisionOrigin[2]);
 const clipHigh=Float32Array.from(originClip),clipLow=Float32Array.from(originClip.map((v,i)=>v-clipHigh[i]));
 gl.useProgram(__splitProgram);
 gl.uniformMatrix4fv(n.precisionLinear,false,new Float32Array(pv));
 gl.uniform3fv(n.precisionWorldOrigin,new Float32Array(__precisionOrigin));
 gl.uniform4fv(n.precisionClipOriginHigh,clipHigh);
 gl.uniform4fv(n.precisionClipOriginLow,clipLow);
 gl.uniform3fv(n.color,color);
 gl.uniform1f(n.opacity,1);
 gl.uniform1f(n.kind,1);
 const hbound=__splitBind(n.precisionHigh,h),lbound=__splitBind(n.precisionLow,l),normal=__splitBind(n.normal,g.nbo);
 if(!hbound.bound||!lbound.bound||!normal.bound||h===l||hbound.bytes!==pack.high.byteLength||lbound.bytes!==pack.low.byteLength)
  throw Error('split draw did not bind both expected float arrays');
 gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,g.ibo);
 gl.drawElements(gl.TRIANGLES,g.count,g.indexType||gl.UNSIGNED_SHORT,0);
 const pipeError=gl.getError();
 gl.disableVertexAttribArray(n.precisionLow);
 gl.useProgram(oldProgram);
 if(pipeError!==gl.NO_ERROR)throw Error('split draw GL error '+pipeError);
 __splitLatest={
   key,branch:__positionPath,high:hbound,low:lbound,normal,
   indices:g.count,glError:pipeError,programRestored:gl.getParameter(gl.CURRENT_PROGRAM)===oldProgram,
   precision:gl.getShaderPrecisionFormat(gl.VERTEX_SHADER,gl.HIGH_FLOAT).precision,
   // Real view/projection state and separately bound shader contributions are captured for replay/checks.
   pv:Array.from(pv),originClipHigh:Array.from(clipHigh),originClipLow:Array.from(clipLow),
   nonzeroResiduals:pack.low.reduce((n,x)=>n+(x!==0?1:0),0)
 };
 return __splitLatest;
}
window.__splitPrecisionRead=()=>__splitLatest;
window.__precisionPackedForAudit=(key)=>{
 const a=__splitCache.get(key);if(!a)throw Error('not drawn: '+key);
 function encode(v){
  // Copy exact uploaded Float32 bytes, preserving logical world origin separately.
  const q=new Uint8Array(v.buffer,v.byteOffset,v.byteLength);
  let buf='';for(let i=0;i<q.length;i+=16384)buf+=String.fromCharCode(...q.subarray(i,i+16384));return btoa(buf);
 }
 return {key,origin:__precisionOrigin,high:encode(a.pack.high),low:encode(a.pack.low),shader:__splitVertexSource,branch:__positionPath};
};
