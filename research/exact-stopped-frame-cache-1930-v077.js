/* Research-only exact whole-colour-frame cache, stopped opaque normal display.
   No texture is reused for another pose, camera, source generation, display
   state or buffer size. Moving and all debug / translucent / highlight modes
   use the ordinary path. Depth is not reused; future frames clear it. */
let qa1930Enabled=false,qa1930Cache=new Map(),qa1930Bytes=0,qa1930Seq=0,qa1930IDs=new WeakMap(),qa1930Shader=null,qa1930VAO=null,qa1930Counters={hits:0,misses:0,fallback:0,evictions:0,copies:0,copyFallback:0};
const qa1930Base=drawScene,qa1930Limit=24*1024*1024;
function qa1930Id(x){if(!x||typeof x!=='object')return x??null;if(!qa1930IDs.has(x))qa1930IDs.set(x,++qa1930Seq);return qa1930IDs.get(x)}
function qa1930Mesh(x){return x?[qa1930Id(x),qa1930Id(x.vbo),qa1930Id(x.nbo),qa1930Id(x.ibo),x.count??null,x.indexType??null]:null}
function qa1930Dispose(){for(const q of qa1930Cache.values())gl.deleteTexture(q.tex);qa1930Cache.clear();qa1930Bytes=0}
function qa1930Eligible(){
 return qa1930Enabled&&!v572Moving&&!v572Pending&&!SOFTWARE&&realReady&&handReady&&v58Meshes.size===17&&v73HeadParts.size===22&&v57State.parts.length===79&&settings.scapulaDisplay==='opaque'&&!medicalFocus&&!highlightState.ids.size&&!highlightOnly&&!$('normalLevatorEnable').checked&&!$('rigAxes').checked&&!$('rigLandmarks').checked&&!$('rigAttachments').checked&&!$('rigSurface').checked&&!gl.isContextLost()&&canvas.width*canvas.height*4<=qa1930Limit;
}
function qa1930Key(){
 const controls=[...document.querySelectorAll('input,select')].filter(x=>x.id).map(e=>[e.id,e.type==='checkbox'?e.checked:e.value]);
 const meshes=[
  Object.entries(realMesh).map(([k,m])=>[k,qa1930Mesh(m)]),
  Object.entries(handMeshSet()).map(([k,m])=>[k,qa1930Mesh(m)]),
  [...v58Meshes].map(([k,m])=>[k,qa1930Id(m),qa1930Id(m.common),qa1930Mesh(m.g)]),
  v57State.parts.map(x=>[x.id,qa1930Mesh(x.g),x.color]),
  [...v73HeadParts].map(([k,m])=>[k,qa1930Id(m),qa1930Mesh(m.g)]),
  [...v73NeckMuscles].map(([k,m])=>[k,qa1930Id(m),qa1930Id(m.common),qa1930Mesh(m.g)])
 ];
 return JSON.stringify([canvas.width,canvas.height,Array.from(pv),[state.yaw,state.pitch,state.target,state.zoom],settings,v56Side,v56ReadPose(),v56PoseBySide,v56Other.key,boneShown,controls,v73NeckAngleValue(),v73NeckPose?.transforms,qa1930Id(v73Renderer),v73Renderer?.backend,meshes]);
}
function qa1930Make(){
 if(qa1930Shader)return;
 const mk=(kind,src)=>{let s=gl.createShader(kind);gl.shaderSource(s,src);gl.compileShader(s);if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));return s};
 let v=mk(gl.VERTEX_SHADER,'#version 300 es\nvoid main(){vec2 p=gl_VertexID==0?vec2(-1.,-1.):gl_VertexID==1?vec2(3.,-1.):vec2(-1.,3.);gl_Position=vec4(p,0.,1.);}'),f=mk(gl.FRAGMENT_SHADER,'#version 300 es\nprecision highp float;uniform highp sampler2D frameTex;out vec4 frag;void main(){frag=texelFetch(frameTex,ivec2(gl_FragCoord.xy),0); }');
 qa1930Shader=gl.createProgram();gl.attachShader(qa1930Shader,v);gl.attachShader(qa1930Shader,f);gl.linkProgram(qa1930Shader);if(!gl.getProgramParameter(qa1930Shader,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(qa1930Shader));gl.deleteShader(v);gl.deleteShader(f);qa1930VAO=gl.createVertexArray();
}
function qa1930Replay(q){
 qa1930Make();const prior=gl.getParameter(gl.CURRENT_PROGRAM),vao=gl.getParameter(gl.VERTEX_ARRAY_BINDING),active=gl.getParameter(gl.ACTIVE_TEXTURE),mask=gl.getParameter(gl.DEPTH_WRITEMASK),cm=Array.from(gl.getParameter(gl.COLOR_WRITEMASK)),caps=[gl.DEPTH_TEST,gl.BLEND,gl.CULL_FACE,gl.DITHER,gl.SCISSOR_TEST].map(k=>[k,gl.isEnabled(k)]);
 gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.viewport(0,0,q.w,q.h);gl.colorMask(true,true,true,true);gl.depthMask(true);gl.clear(gl.DEPTH_BUFFER_BIT);gl.depthMask(false);for(const [k]of caps)gl.disable(k);
 gl.activeTexture(gl.TEXTURE0);const prev=gl.getParameter(gl.TEXTURE_BINDING_2D);gl.bindTexture(gl.TEXTURE_2D,q.tex);gl.useProgram(qa1930Shader);gl.bindVertexArray(qa1930VAO);gl.uniform1i(gl.getUniformLocation(qa1930Shader,'frameTex'),0);gl.drawArrays(gl.TRIANGLES,0,3);
 gl.bindTexture(gl.TEXTURE_2D,prev);gl.activeTexture(active);gl.bindVertexArray(vao);gl.useProgram(prior||program);gl.depthMask(mask);gl.colorMask(...cm);for(const [k,v]of caps)v?gl.enable(k):gl.disable(k);
 if(gl.getError())throw Error('exact stopped replay GL error');highlightDrawn=q.highlight;v56DrawMirror=false;v76NormalRendered=false;
}
function qa1930Copy(key){
 const w=canvas.width,h=canvas.height,bytes=w*h*4;const active=gl.getParameter(gl.ACTIVE_TEXTURE);gl.activeTexture(gl.TEXTURE0);const prior=gl.getParameter(gl.TEXTURE_BINDING_2D);const tex=gl.createTexture();gl.bindTexture(gl.TEXTURE_2D,tex);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
 gl.copyTexImage2D(gl.TEXTURE_2D,0,gl.RGBA,0,0,w,h,0);let err=gl.getError();if(err){
  const raw=new Uint8Array(bytes);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);if(gl.getError())throw Error('frame copy/read failed '+err);gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,w,h,0,gl.RGBA,gl.UNSIGNED_BYTE,raw);if(gl.getError())throw Error('frame texture upload failed');qa1930Counters.copyFallback++;
 }
 gl.bindTexture(gl.TEXTURE_2D,prior);gl.activeTexture(active);qa1930Counters.copies++;
 while(qa1930Cache.size>=4||qa1930Bytes+bytes>qa1930Limit){const [k,c]=qa1930Cache.entries().next().value;gl.deleteTexture(c.tex);qa1930Cache.delete(k);qa1930Bytes-=c.bytes;qa1930Counters.evictions++}
 qa1930Cache.set(key,{tex,w,h,bytes,highlight:highlightDrawn});qa1930Bytes+=bytes;
}
drawScene=function(){
 if(!qa1930Eligible()){if(qa1930Enabled&&!v572Moving)qa1930Counters.fallback++;return qa1930Base()}
 v56RefreshOther();const key=qa1930Key(),q=qa1930Cache.get(key);
 if(q){qa1930Counters.hits++;qa1930Cache.delete(key);qa1930Cache.set(key,q);return qa1930Replay(q)}
 qa1930Counters.misses++;const r=qa1930Base();const after=qa1930Key();if(after===key&&gl.getParameter(gl.FRAMEBUFFER_BINDING)===null)qa1930Copy(key);return r;
};
window.__qa1930={mode(on,clear=false){qa1930Enabled=!!on;if(clear){qa1930Dispose();qa1930Counters={hits:0,misses:0,fallback:0,evictions:0,copies:0,copyFallback:0}}},
 status(){return {...qa1930Counters,entries:qa1930Cache.size,bytes:qa1930Bytes,eligible:qa1930Eligible()}},
 staticPose(e,plane=90){$('elev').value=String(e);$('plane').value=String(plane);v572Moving=false;v572Pending=false;update();return {angle:settings.elev,plane:settings.plane}}
};
