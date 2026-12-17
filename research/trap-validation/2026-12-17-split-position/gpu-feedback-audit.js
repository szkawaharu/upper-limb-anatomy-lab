/* Scratch WebGL2 comparison, reuses the exact diagnostic draw math. */
window.runPrecisionFeedback = ({ source, cases }) => {
 const canvas=document.createElement('canvas');
 const gl=canvas.getContext('webgl2',{antialias:false,preserveDrawingBuffer:false});
 if(!gl)throw Error('WebGL2 needed for independent transform feedback');
 const packed = s => {
  const a=atob(s); const b=new Uint8Array(a.length);
  for(let i=0;i<a.length;i++)b[i]=a.charCodeAt(i);
  return new Float32Array(b.buffer);
 };
 const to64 = a => {
  const bytes=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let raw='';
  for(let i=0;i<bytes.length;i+=16384)raw+=String.fromCharCode(...bytes.subarray(i,i+16384));
  return btoa(raw);
 };
 const glsl=(type,text)=>{
  const sh=gl.createShader(type);gl.shaderSource(sh,text);gl.compileShader(sh);
  if(!gl.getShaderParameter(sh,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(sh));
  return sh;
 };
 const frag=glsl(gl.FRAGMENT_SHADER,`#version 300 es
precision highp float;
out vec4 pixel;
void main(){pixel=vec4(1.0);}`);
 const marker='gl_Position=sum+(residual+precisionClipOriginLow+lo);';
 if(source.split(marker).length!==2)throw Error('diagnostic shader transform mismatch');
 const moving=source.replaceAll('attribute ','in ').replaceAll('varying ','out ')
  .replace('void main(){','out vec4 observedClip;out vec3 observedHigh;out vec3 observedLow;\nvoid main(){')
  .replace(marker, marker+'observedClip=gl_Position;observedHigh=precisionHigh;observedLow=precisionLow;');
 const abs=`#version 300 es
precision highp float;
in vec3 world;
uniform mat4 precisionLinear;
out vec4 observedClip;out vec3 observedHigh;out vec3 observedLow;
void main(){gl_Position=precisionLinear*vec4(world,1.0); observedClip=gl_Position; observedHigh=world; observedLow=vec3(0.0);}`;
 function prog(text){
  const q=gl.createProgram();
  const vs=glsl(gl.VERTEX_SHADER,text);gl.attachShader(q,vs);gl.attachShader(q,frag);
  gl.transformFeedbackVaryings(q,['observedClip','observedHigh','observedLow'],gl.INTERLEAVED_ATTRIBS);
  gl.linkProgram(q);if(!gl.getProgramParameter(q,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(q));
  return q;
 }
 const pSplit=prog('#version 300 es\n'+moving),pAbs=prog(abs);
 function run(program,buffers,uniforms,vertices){
  const vao=gl.createVertexArray();gl.bindVertexArray(vao);gl.useProgram(program);
  let input=[];
  for(const [name,data] of Object.entries(buffers)){
   const i=gl.getAttribLocation(program,name);
   if(i<0)throw Error('attribute absent '+name);
   const g=gl.createBuffer();input.push(g);gl.bindBuffer(gl.ARRAY_BUFFER,g);gl.bufferData(gl.ARRAY_BUFFER,data,gl.STATIC_DRAW);
   gl.enableVertexAttribArray(i);gl.vertexAttribPointer(i,3,gl.FLOAT,false,0,0);
  }
  for(const [u,p] of Object.entries(uniforms)){
   const l=gl.getUniformLocation(program,u);
   if(l===null){ if(u==='precisionWorldOrigin')continue;throw Error('uniform absent '+u); }
   if(p.length===16)gl.uniformMatrix4fv(l,false,p);
   else if(p.length===4)gl.uniform4fv(l,p);
   else if(p.length===3)gl.uniform3fv(l,p);
  }
  const feedback=gl.createTransformFeedback();gl.bindTransformFeedback(gl.TRANSFORM_FEEDBACK,feedback);
  const b=gl.createBuffer();gl.bindBuffer(gl.TRANSFORM_FEEDBACK_BUFFER,b);
  const data=new Float32Array(vertices*10);
  gl.bufferData(gl.TRANSFORM_FEEDBACK_BUFFER,data.byteLength,gl.DYNAMIC_READ);
  gl.bindBufferBase(gl.TRANSFORM_FEEDBACK_BUFFER,0,b);
  gl.enable(gl.RASTERIZER_DISCARD);gl.beginTransformFeedback(gl.POINTS);gl.drawArrays(gl.POINTS,0,vertices);gl.endTransformFeedback();gl.disable(gl.RASTERIZER_DISCARD);
  gl.getBufferSubData(gl.TRANSFORM_FEEDBACK_BUFFER,0,data);
  const failure=gl.getError();
  if(failure!==gl.NO_ERROR)throw Error('WebGL2 execution error '+failure);
  gl.bindVertexArray(null);gl.bindBufferBase(gl.TRANSFORM_FEEDBACK_BUFFER,0,null);
  gl.bindTransformFeedback(gl.TRANSFORM_FEEDBACK,null);
  gl.deleteBuffer(b);gl.deleteTransformFeedback(feedback);
  for(const a of input)gl.deleteBuffer(a);
  gl.deleteVertexArray(vao);
  return to64(data);
 }
 return {
  vendor:gl.getParameter(gl.VENDOR),renderer:gl.getParameter(gl.RENDERER),
  version:gl.getParameter(gl.VERSION),
  feedback: cases.map(c=>{
   const high=packed(c.high),low=packed(c.low),absolute=packed(c.absolute);
   if(high.length!==low.length||high.length!==absolute.length||high.length%3)throw Error('mismatched position count');
   const absentNormal=gl.getAttribLocation(pSplit,'normal')<0;
   // Compiler may prune normal/W, since this pass checks only clip and position streams.
   return {case:c.case,normalPruned:absentNormal,vertices:high.length/3,
      split:run(pSplit,{precisionHigh:high,precisionLow:low},{precisionLinear:c.pv,precisionClipOriginHigh:c.originClipHigh,precisionClipOriginLow:c.originClipLow,precisionWorldOrigin:c.origin},high.length/3),
      absolute:run(pAbs,{world:absolute},{precisionLinear:c.pv},high.length/3)};
  })
 };
};
