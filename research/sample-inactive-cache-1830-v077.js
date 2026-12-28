// Isolated 4-sample inactive-arm opaque depth-cache composition. Each sample has an independent cache; ordinary stopped rendering unchanged.
// Cache draws alone, then composite exact color and sampled depth at the same
// framebuffer coordinates after head/torso and before active arm. Never
// include translucent scapula or research reference rendering.
let qaInactiveEnabled=false,qaInactiveCache=null,qaInactiveCaches=new Map(),qaInactiveStats={hits:0,misses:0,fallback:0,ms:0,compositeMs:0},qaInactiveProgram=null,qaInactiveVAO=null;
function qaInactiveDispose(){
 for(const c of qaInactiveCaches.values()){gl.deleteTexture(c.color);gl.deleteTexture(c.depth);gl.deleteFramebuffer(c.f)}qaInactiveCaches.clear();qaInactiveCache=null
}
function qaInactiveReady(w,h){
 if(qaInactiveCaches.size&&[...qaInactiveCaches.values()].some(c=>c.w!==w||c.h!==h))qaInactiveDispose();
 const slot=JSON.stringify(qa91Shift);qaInactiveCache=qaInactiveCaches.get(slot)||null;if(qaInactiveCache)return;
 const saved=gl.getParameter(gl.FRAMEBUFFER_BINDING);
 const f=gl.createFramebuffer();gl.bindFramebuffer(gl.FRAMEBUFFER,f);
 const mk=(internal,format,type)=>{const t=gl.createTexture();gl.bindTexture(gl.TEXTURE_2D,t);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);gl.texImage2D(gl.TEXTURE_2D,0,internal,w,h,0,format,type,null);return t};
 const color=mk(gl.RGBA8,gl.RGBA,gl.UNSIGNED_BYTE),depth=mk(gl.DEPTH_COMPONENT24,gl.DEPTH_COMPONENT,gl.UNSIGNED_INT);
 gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,color,0);gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.DEPTH_ATTACHMENT,gl.TEXTURE_2D,depth,0);
 if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error('inactive cache framebuffer incomplete');
 gl.bindTexture(gl.TEXTURE_2D,null);gl.bindFramebuffer(gl.FRAMEBUFFER,saved);
 qaInactiveCache={f,color,depth,w,h,key:null,handles:null,highlight:0,bytes:w*h*8};qaInactiveCaches.set(slot,qaInactiveCache);
}
function qaInactiveKey(){
 const handles=[...Object.values(v56Other.geom).flatMap(g=>[g,g?.vbo,g?.nbo,g?.ibo]),...Object.values(realMesh).flatMap(g=>[g,g?.vbo,g?.nbo,g?.ibo]),...Object.values(handMeshSet()).flatMap(g=>[g,g?.vbo,g?.nbo,g?.ibo]),...Array.from(v58Meshes.values()).flatMap(x=>[x,x.g,x.g?.vbo,x.g?.nbo,x.g?.ibo,x.common])];
 const controls=[...document.querySelectorAll('input,select')].filter(el=>el.id&&!v56PoseFields.includes(el.id)&&!['v56Side','zoomLevel'].includes(el.id)).map(e=>[e.id,e.type==='checkbox'?e.checked:e.value]);
 const key=JSON.stringify([pv,qa91Buffers.w,qa91Buffers.h,qa91Shift,v56Inactive(),v56Other.key,v56Other.real,v56Other.hand,settings.sync,boneShown,controls,highlightOnly,[...highlightState.ids],highlightState.side,highlightState.dim,v73NeckAngleValue(),v73NeckPose?.transforms,realReady,handReady,v58Meshes.size,v56DrawMirror]);
 return {key,handles}
}
function qaInactiveComposite(){
 if(!qaInactiveProgram){
  const mk=(type,src)=>{const sh=gl.createShader(type);gl.shaderSource(sh,src);gl.compileShader(sh);if(!gl.getShaderParameter(sh,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(sh));return sh};
  qaInactiveProgram=gl.createProgram();gl.attachShader(qaInactiveProgram,mk(gl.VERTEX_SHADER,'#version 300 es\nvoid main(){vec2 p=gl_VertexID==0?vec2(-1.,-1.):gl_VertexID==1?vec2(3.,-1.):vec2(-1.,3.);gl_Position=vec4(p,0.,1.);}'));
  gl.attachShader(qaInactiveProgram,mk(gl.FRAGMENT_SHADER,'#version 300 es\nprecision highp float;uniform highp sampler2D ctex;uniform highp sampler2D dtex;out vec4 frag;void main(){ivec2 p=ivec2(gl_FragCoord.xy);float d=texelFetch(dtex,p,0).r;if(d>=1.0)discard;frag=texelFetch(ctex,p,0);gl_FragDepth=d;}'));
  gl.linkProgram(qaInactiveProgram);if(!gl.getProgramParameter(qaInactiveProgram,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(qaInactiveProgram));qaInactiveVAO=gl.createVertexArray();
 }
 const t=performance.now(),dith=gl.isEnabled(gl.DITHER),active=gl.getParameter(gl.ACTIVE_TEXTURE);
 gl.bindVertexArray(qaInactiveVAO);gl.useProgram(qaInactiveProgram);gl.disable(gl.DITHER);gl.disable(gl.BLEND);gl.enable(gl.DEPTH_TEST);gl.depthMask(true);
 gl.activeTexture(gl.TEXTURE0);gl.bindTexture(gl.TEXTURE_2D,qaInactiveCache.color);gl.uniform1i(gl.getUniformLocation(qaInactiveProgram,'ctex'),0);
 gl.activeTexture(gl.TEXTURE1);gl.bindTexture(gl.TEXTURE_2D,qaInactiveCache.depth);gl.uniform1i(gl.getUniformLocation(qaInactiveProgram,'dtex'),1);
 gl.drawArrays(gl.TRIANGLES,0,3);gl.bindTexture(gl.TEXTURE_2D,null);gl.activeTexture(gl.TEXTURE0);gl.bindTexture(gl.TEXTURE_2D,null);gl.activeTexture(active);gl.bindVertexArray(null);gl.useProgram(program);if(dith)gl.enable(gl.DITHER);
 qaInactiveStats.compositeMs+=performance.now()-t;if(gl.getError())throw Error('inactive depth composition error');
}
function qaInactiveDraw(draw){
 if(!qaInactiveEnabled||!v572Moving||qa91Mode!=='cache'||SOFTWARE||!qa91Buffers||!realReady||v58Meshes.size!==17||settings.scapulaDisplay!=='opaque'||$('normalLevatorEnable').checked||$('rigAxes').checked||$('rigLandmarks').checked||$('rigAttachments').checked||$('rigSurface').checked){
  if(qaInactiveEnabled&&v572Moving)qaInactiveStats.fallback++;return draw()
 }
 const t=performance.now(),{w,h}=qa91Buffers,work={f:gl.getParameter(gl.FRAMEBUFFER_BINDING)};qaInactiveReady(w,h);const k=qaInactiveKey(),c=qaInactiveCache,hit=k.key===c.key&&c.handles&&k.handles.length===c.handles.length&&k.handles.every((x,i)=>x===c.handles[i]);
 if(!hit){qaInactiveStats.misses++;const before=highlightDrawn;gl.bindFramebuffer(gl.FRAMEBUFFER,c.f);gl.viewport(0,0,w,h);gl.clearColor(0,0,0,0);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);draw();c.highlight=highlightDrawn-before;const after=qaInactiveKey();c.key=after.key;c.handles=after.handles;gl.bindFramebuffer(gl.FRAMEBUFFER,work.f);gl.viewport(0,0,w,h)}
 else{qaInactiveStats.hits++;highlightDrawn+=c.highlight}
 qaInactiveComposite();qaInactiveStats.ms+=performance.now()-t;
}
window.__qaInactiveHook=qaInactiveDraw;
window.__qaInactive={
 mode(enabled,reset=true){qaInactiveEnabled=enabled;qaInactiveStats={hits:0,misses:0,fallback:0,ms:0,compositeMs:0};if(reset)for(const c of qaInactiveCaches.values()){c.key=null;c.handles=null}},
 dispose(){qaInactiveDispose()},
 status(){return {...qaInactiveStats,bytes:[...qaInactiveCaches.values()].reduce((s,c)=>s+c.bytes,0),sampleSlots:qaInactiveCaches.size}},
 pose(p){__qa91.elev(p.elev);v572Moving=true},
 mutate(which){
 if(which==='camera'){state.yaw+=.15}
 if(which==='inactive'){v56PoseBySide[v56Inactive()]={...v56PoseBySide[v56Inactive()],elev:35};v56Other.key=null}
 if(which==='neck'){$('neckRotation').value=20;$('neckRotation').dispatchEvent(new Event('input'));v572Moving=true}
 if(which==='highlight'){const el=$('muscleHighlightSelect');el.value='atlas:v60DeltMid';el.dispatchEvent(new Event('change'));v572Moving=true}
 if(which==='translucent'){settings.scapulaDisplay='translucent';$('scapulaDisplay').value='translucent'}
 return which
 }
};
