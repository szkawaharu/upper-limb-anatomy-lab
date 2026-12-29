/* Research-only exact WebGL1 command capture. The ordinary viewer still draws normally.
 * Record real buffer bytes and GL commands, not a reconstructed anatomy renderer.
 * No product change, no actual speed or device guarantee.
 */
(function(){
'use strict';
const P=WebGLRenderingContext.prototype;const original={};const C=new WeakMap(),ids=new WeakMap();let next=1;
const methods=['createBuffer','deleteBuffer','bindBuffer','bufferData','createShader','shaderSource','compileShader','createProgram','attachShader','linkProgram','useProgram','getUniformLocation','getAttribLocation','getExtension','uniform1f','uniform2fv','uniform3fv','uniform4fv','uniformMatrix4fv','enableVertexAttribArray','disableVertexAttribArray','vertexAttribPointer','enable','disable','depthMask','blendFunc','viewport','clearColor','clear','drawElements'];
function viewer(g){return g.canvas&&g.canvas.id==='viewer'}
function data(g){if(!C.has(g))C.set(g,{buffers:new Map(),programs:new Map(),shaders:new Map(),uniforms:new Map(),bound:new Map(),extensions:new Set(),currentProgram:0,version:0,frame:null,mutations:[],states:new Map()});return C.get(g)}
function ident(obj){if(obj===null||obj===undefined)return 0;if(!ids.has(obj))ids.set(obj,next++);return ids.get(obj)}
function clone(a){if(ArrayBuffer.isView(a))return new a.constructor(a);if(a instanceof ArrayBuffer)return a.slice(0);if(Array.isArray(a))return a.slice();return a}
function objArg(a){return a&&typeof a==='object'&&!Array.isArray(a)&&!ArrayBuffer.isView(a)&&!(a instanceof ArrayBuffer)?{id:ident(a)}:clone(a)}
function rec(d,name,args){if(d.frame)d.frame.push([name,...args.map(objArg)])}
for(const name of methods){
 const f=P[name];if(typeof f!=='function')throw Error('missing original GL '+name);original[name]=f;
 P[name]=function(...args){
  const on=viewer(this);if(!on)return f.apply(this,args);const d=data(this);let out;
  if(name==='bufferData'){
   const [target,src,usage]=args,cur=d.bound.get(target);if(!cur)throw Error('capture bufferData no binding');
   const v=clone(src);out=f.apply(this,args);d.buffers.set(cur,{id:cur,target,usage,src:v,version:++d.version});if(d.frame)d.frame.push(['bufferData',target,v,usage]);return out
  }
  out=f.apply(this,args);
  switch(name){
   case 'createBuffer': {const id=ident(out);d.buffers.set(id,{id,target:null,usage:null,src:null,version:++d.version});if(d.frame)d.frame.push(['createBuffer',id]);break}
   case 'deleteBuffer':{const id=ident(args[0]);d.buffers.delete(id);d.mutations.push({delete:id,version:++d.version});if(d.frame)d.frame.push(['deleteBuffer',id]);break}
   case 'bindBuffer':d.bound.set(args[0],ident(args[1]));rec(d,name,args);break;
   case 'createShader':{let id=ident(out);d.shaders.set(id,{id,type:args[0],source:null});if(d.frame)d.frame.push(['createShader',id,args[0]]);break}
   case 'shaderSource':d.shaders.get(ident(args[0])).source=args[1];rec(d,name,args);break;
   case 'compileShader':rec(d,name,args);break;
   case 'createProgram':{let id=ident(out);d.programs.set(id,{id,shaders:[],uniforms:[],attribs:[]});if(d.frame)d.frame.push(['createProgram',id]);break}
   case 'attachShader':d.programs.get(ident(args[0])).shaders.push(ident(args[1]));rec(d,name,args);break;
   case 'linkProgram':rec(d,name,args);break;
   case 'getUniformLocation':{if(out!==null){const id=ident(out);d.programs.get(ident(args[0])).uniforms.push({id,name:args[1]});d.uniforms.set(id,args[1]);if(d.frame)d.frame.push(['getUniformLocation',ident(args[0]),args[1],id])}break}
   case 'getAttribLocation':d.programs.get(ident(args[0])).attribs.push({loc:out,name:args[1]});if(d.frame)d.frame.push(['getAttribLocation',ident(args[0]),args[1],out]);break;
   case 'getExtension':if(out)d.extensions.add(args[0]);break;
   case 'useProgram':d.currentProgram=ident(args[0]);rec(d,name,args);break;
   case 'enable':case 'disable':d.states.set('cap:'+args[0],[name,...args]);rec(d,name,args);break;
   case 'depthMask':case 'blendFunc':case 'clearColor':d.states.set(name,[name,...args]);rec(d,name,args);break;
   default:rec(d,name,args);
  }
  return out
 };
}
window.__qaWorkerCapture={
 snapshot(since=0){
  const g=document.querySelector('#viewer').getContext('webgl');const d=data(g);
  const rows=[...d.buffers.values()].filter(x=>x.version>since).map(x=>({...x,src:clone(x.src)}));
  return {version:d.version,width:g.canvas.width,height:g.canvas.height,attrs:g.getContextAttributes(),samples:g.getParameter(g.SAMPLES),depth:g.getParameter(g.DEPTH_BITS),shaders:[...d.shaders.values()],programs:[...d.programs.values()],extensions:[...d.extensions],currentProgram:d.currentProgram,states:[...d.states.values()],buffers:rows,deletes:d.mutations.filter(x=>x.version>since).map(x=>x.delete),bytes:rows.reduce((s,x)=>s+(typeof x.src==='number'?x.src:x.src?.byteLength||0),0)}
 },
 begin(){const d=data(document.querySelector('#viewer').getContext('webgl'));if(d.frame)throw Error('capture already active');d.frame=[]},
 end(){const d=data(document.querySelector('#viewer').getContext('webgl'));const q=d.frame;if(!q)throw Error('capture not active');d.frame=null;return q},
 stop(){const d=data(document.querySelector('#viewer').getContext('webgl'));d.frame=null}
};
})();