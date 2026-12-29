/* Research-only dedicated worker replay of the viewer's actual GL1 command packets. */
'use strict';
let canvas=null,gl=null,currentProgram=0;const objects=new Map(),attribs=new Map(),programIds=new Set(),shaderIds=new Set(),exts=new Set();
function obj(id){if(id===0)return null;const x=objects.get(id);if(x===undefined)throw Error('unknown GL object '+id);return x}
function decode(x){return x&&typeof x==='object'&&'id'in x&&!ArrayBuffer.isView(x)?obj(x.id):x}
function setProgram(id){currentProgram=id;gl.useProgram(obj(id))}
function glInfo(){const a=gl.getContextAttributes();return {attrs:a,samples:gl.getParameter(gl.SAMPLES),depth:gl.getParameter(gl.DEPTH_BITS),version:gl.getParameter(gl.VERSION)}}
function apply(snapshot){
 const t=performance.now();if(!gl){canvas=new OffscreenCanvas(snapshot.width,snapshot.height);gl=canvas.getContext('webgl',snapshot.attrs);if(!gl)throw Error('OffscreenCanvas WebGL unavailable')}
 for(const name of snapshot.extensions)if(!exts.has(name)){if(!gl.getExtension(name))throw Error('worker extension unavailable '+name);exts.add(name)}
 for(const s of snapshot.shaders)if(!shaderIds.has(s.id)){const o=gl.createShader(s.type);gl.shaderSource(o,s.source);gl.compileShader(o);if(!gl.getShaderParameter(o,gl.COMPILE_STATUS))throw Error('worker shader '+gl.getShaderInfoLog(o));objects.set(s.id,o);shaderIds.add(s.id)}
 for(const p of snapshot.programs){
  if(!programIds.has(p.id)){const o=gl.createProgram();for(const id of p.shaders)gl.attachShader(o,obj(id));gl.linkProgram(o);if(!gl.getProgramParameter(o,gl.LINK_STATUS))throw Error('worker program '+gl.getProgramInfoLog(o));objects.set(p.id,o);programIds.add(p.id)}
  const m=new Map;for(const a of p.attribs){const v=gl.getAttribLocation(obj(p.id),a.name);if((v<0)!==(a.loc<0))throw Error('attribute active status mismatch '+a.name);m.set(a.loc,v)}attribs.set(p.id,m);
  for(const u of p.uniforms){const loc=gl.getUniformLocation(obj(p.id),u.name);if(loc===null)throw Error('worker uniform unavailable '+u.name);objects.set(u.id,loc)}
 }
 for(const id of snapshot.deletes){if(objects.has(id)){gl.deleteBuffer(obj(id));objects.delete(id)}}
 for(const b of snapshot.buffers){if(!objects.has(b.id))objects.set(b.id,gl.createBuffer());if(b.target!==null&&b.src!==null){gl.bindBuffer(b.target,obj(b.id));gl.bufferData(b.target,b.src,b.usage)}}
 setProgram(snapshot.currentProgram);for(const [f,...args]of snapshot.states)gl[f](...args);gl.finish();const err=gl.getError();if(err)throw Error('worker upload GL error '+err);
 return {info:glInfo(),uploadedBuffers:snapshot.buffers.length,bytes:snapshot.bytes,setupMs:performance.now()-t}
}
function replay(packet){
 const t0=performance.now();if(canvas.width!==packet.width||canvas.height!==packet.height){canvas.width=packet.width;canvas.height=packet.height}
 for(let ix=0;ix<packet.commands.length;ix++){const row=packet.commands[ix], [name,...args]=row;try{
  if(name==='createShader'){const o=gl.createShader(args[1]);objects.set(args[0],o);shaderIds.add(args[0]);continue}
  if(name==='createProgram'){const o=gl.createProgram();objects.set(args[0],o);programIds.add(args[0]);continue}
  if(name==='getUniformLocation'){const v=gl.getUniformLocation(obj(args[0]),args[1]);if(v===null)throw Error('new inactive uniform '+args[1]);objects.set(args[2],v);continue}
  if(name==='getAttribLocation'){const v=gl.getAttribLocation(obj(args[0]),args[1]);const m=attribs.get(args[0])||new Map();m.set(args[2],v);attribs.set(args[0],m);continue}
  if(name==='createBuffer'){if(objects.has(args[0]))throw Error('duplicate worker create '+args[0]);objects.set(args[0],gl.createBuffer());continue}
  if(name==='deleteBuffer'){if(objects.has(args[0])){gl.deleteBuffer(obj(args[0]));objects.delete(args[0])}continue}
  if(name==='useProgram'){setProgram(args[0]?.id??0);continue}
  if(name==='enableVertexAttribArray'||name==='disableVertexAttribArray'||name==='vertexAttribPointer'){const loc=attribs.get(currentProgram)?.get(args[0])??args[0];gl[name](loc,...args.slice(1));continue}
  gl[name](...args.map(decode))
 }catch(err){throw Error('command '+ix+' '+name+' args '+JSON.stringify(args.map(a=>a&&a.id!==undefined?{id:a.id}:ArrayBuffer.isView(a)?{type:a.constructor.name,size:a.byteLength}:a)).slice(0,400)+' '+String(err))}
 }
 const submitMs=performance.now()-t0;gl.finish();const finishMs=performance.now()-t0;const raw=new Uint8Array(packet.width*packet.height*4);gl.readPixels(0,0,packet.width,packet.height,gl.RGBA,gl.UNSIGNED_BYTE,raw);let readMs=performance.now()-t0;const err=gl.getError();if(err)throw Error('worker render GL error '+err);
 const bm=canvas.transferToImageBitmap();return {width:packet.width,height:packet.height,raw,bitmap:bm,submitMs,finishMs,readMs,bitmapMs:performance.now()-t0,info:glInfo()}
}
onmessage=e=>{const {id,type,payload}=e.data;try{
 if(type==='capability'){const oc=new OffscreenCanvas(4,4),g=oc.getContext('webgl',{antialias:true,alpha:false,preserveDrawingBuffer:false});postMessage({id,ok:true,capable:!!g,attrs:g?.getContextAttributes(),samples:g?.getParameter(g.SAMPLES),depth:g?.getParameter(g.DEPTH_BITS)});return}
 if(type==='snapshot'){postMessage({id,ok:true,...apply(payload)});return}
 if(type==='render'){const r=replay(payload);postMessage({id,ok:true,...r},[r.raw.buffer,r.bitmap]);return}
 throw Error('unknown command')
 }catch(e){postMessage({id,ok:false,error:String(e?.stack||e)})}};
