/* Research-only explicit four observed MSAA sample positions, independent
 color/depth buffers. Correct linear orthographic W/N interpolation to
 original pixel center. Preserve all original model geometry and draw order.
 Compare actual ordinary AA first; no product adoption. */
const qa91Points=[[.375,.125],[.875,.375],[.125,.625],[.625,.875]];
let qa91Mode='ordinary',qa91Shift=[0,0],qa91Correct=0,qa91Size=[1,1],qa91Buffers=null,qa91Program=null,qa91VAO=null,qa91Stats={},qa91Round=false,qa93Snap=0,qa95Mask=null;
const qa91Loc=new WeakMap(),qa91Use=gl.useProgram.bind(gl);
function qa91Uniforms(p){
 if(!p)return;let l=qa91Loc.get(p);if(!l){l={shift:gl.getUniformLocation(p,'qa91Shift'),size:gl.getUniformLocation(p,'qa91Viewport'),correct:gl.getUniformLocation(p,'qa91Correct'),snap:gl.getUniformLocation(p,'qa93Snap'),grid:gl.getUniformLocation(p,'qa93Grid')};qa91Loc.set(p,l)}
 if(l.shift!==null)gl.uniform2f(l.shift,...qa91Shift);if(l.size!==null)gl.uniform2f(l.size,...qa91Size);if(l.correct!==null)gl.uniform1f(l.correct,qa91Correct);if(l.snap!==null)gl.uniform1f(l.snap,qa93Snap);if(l.grid!==null)gl.uniform1f(l.grid,256);
}
gl.useProgram=function(p){qa91Use(p);qa91Uniforms(p)};
function qa91Target(w,h,withDepth=true){
 const f=gl.createFramebuffer(),tex=gl.createTexture();gl.bindFramebuffer(gl.FRAMEBUFFER,f);gl.bindTexture(gl.TEXTURE_2D,tex);
 gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
 gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
 gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,w,h,0,gl.RGBA,gl.UNSIGNED_BYTE,null);gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,tex,0);
 let dep=null;if(withDepth){dep=gl.createRenderbuffer();gl.bindRenderbuffer(gl.RENDERBUFFER,dep);gl.renderbufferStorage(gl.RENDERBUFFER,gl.DEPTH_COMPONENT24,w,h);gl.framebufferRenderbuffer(gl.FRAMEBUFFER,gl.DEPTH_ATTACHMENT,gl.RENDERBUFFER,dep)}
 if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error('sample FBO incomplete');
 gl.bindTexture(gl.TEXTURE_2D,null);return {f,tex,dep,key:null,handles:null};
}
function qa91Dispose(){if(!qa91Buffers)return;for(const x of [...qa91Buffers.work,...qa91Buffers.cache]){gl.deleteFramebuffer(x.f);gl.deleteTexture(x.tex);if(x.dep)gl.deleteRenderbuffer(x.dep)}qa91Buffers=null}
function qa91Ensure(w,h){
 if(qa91Buffers?.w===w&&qa91Buffers?.h===h)return qa91Buffers;
 qa91Dispose();const work=[],cache=[];for(let i=0;i<4;i++){work.push(qa91Target(w,h));cache.push(qa91Target(w,h))}
 gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.bindRenderbuffer(gl.RENDERBUFFER,null);return qa91Buffers={w,h,work,cache,bytes:w*h*8*8}
}
function qa91Torso(i,work){
 const B=qa91Buffers,cache=B.cache[i],rows=v57VisibleTorso().map(({g,color,id})=>{const a=v73TorsoPose(id);return {g,color,id,q:a?.q||ID,p:a?sub(a.p,qr(a.q,a.rest)):OR}});
 const key=JSON.stringify([pv,B.w,B.h,settings.rib,rows.map(x=>[x.id,x.color,x.q,x.p,x.g.count,x.g.indexType]),qa91Shift,qa93Snap]),handles=rows.flatMap(x=>[x.g,x.g.vbo,x.g.nbo,x.g.ibo]);
 if(key!==cache.key||!cache.handles||handles.length!==cache.handles.length||handles.some((x,j)=>x!==cache.handles[j])){
  qa91Stats.misses++;gl.bindFramebuffer(gl.FRAMEBUFFER,cache.f);gl.viewport(0,0,B.w,B.h);gl.clearColor(.053,.091,.145,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
  for(const x of rows)drawPart(x.g,x.q,x.p,x.color,1,0);cache.key=key;cache.handles=handles;
 }else qa91Stats.hits++;
 gl.bindFramebuffer(gl.READ_FRAMEBUFFER,cache.f);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,work.f);gl.blitFramebuffer(0,0,B.w,B.h,0,0,B.w,B.h,gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT,gl.NEAREST);const err=gl.getError();if(err)throw Error('single-sample cache blit '+err);gl.bindFramebuffer(gl.FRAMEBUFFER,work.f);gl.viewport(0,0,B.w,B.h)
}
function qa91Present(B){
 if(!qa91Program){
  const make=(kind,src)=>{const a=gl.createShader(kind);gl.shaderSource(a,src);gl.compileShader(a);if(!gl.getShaderParameter(a,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(a));return a};
  const vs=make(gl.VERTEX_SHADER,'#version 300 es\nvoid main(){vec2 p=gl_VertexID==0?vec2(-1.,-1.):gl_VertexID==1?vec2(3.,-1.):vec2(-1.,3.);gl_Position=vec4(p,0.,1.);}');
  const fs=make(gl.FRAGMENT_SHADER,'#version 300 es\nprecision highp float;uniform highp sampler2D t0,t1,t2,t3;uniform bool evenMode;out vec4 frag;void main(){ivec2 p=ivec2(gl_FragCoord.xy);vec4 a=texelFetch(t0,p,0),b=texelFetch(t1,p,0),c=texelFetch(t2,p,0),d=texelFetch(t3,p,0);if(evenMode){vec3 q=roundEven((round(a.rgb*255.)+round(b.rgb*255.)+round(c.rgb*255.)+round(d.rgb*255.))*.25)/255.;frag=vec4(q,1.);}else frag=vec4((a.rgb+b.rgb+c.rgb+d.rgb)*.25,1.);}');
  qa91Program=gl.createProgram();gl.attachShader(qa91Program,vs);gl.attachShader(qa91Program,fs);gl.linkProgram(qa91Program);if(!gl.getProgramParameter(qa91Program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(qa91Program));gl.deleteShader(vs);gl.deleteShader(fs);qa91VAO=gl.createVertexArray();
 }
 const active=gl.getParameter(gl.ACTIVE_TEXTURE),vao=gl.getParameter(gl.VERTEX_ARRAY_BINDING),prior=gl.getParameter(gl.CURRENT_PROGRAM),mask=gl.getParameter(gl.DEPTH_WRITEMASK),caps=[gl.DEPTH_TEST,gl.BLEND,gl.CULL_FACE,gl.DITHER,gl.SCISSOR_TEST].map(k=>[k,gl.isEnabled(k)]),tex=[];
 gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.viewport(0,0,B.w,B.h);gl.depthMask(false);for(const [k]of caps)gl.disable(k);
 gl.useProgram(qa91Program);gl.bindVertexArray(qa91VAO);gl.uniform1i(gl.getUniformLocation(qa91Program,'evenMode'),qa91Round?1:0);
 for(let i=0;i<4;i++){gl.activeTexture(gl.TEXTURE0+i);tex.push(gl.getParameter(gl.TEXTURE_BINDING_2D));gl.bindTexture(gl.TEXTURE_2D,B.work[i].tex);gl.uniform1i(gl.getUniformLocation(qa91Program,'t'+i),i)}
 gl.drawArrays(gl.TRIANGLES,0,3);
 for(let i=0;i<4;i++){gl.activeTexture(gl.TEXTURE0+i);gl.bindTexture(gl.TEXTURE_2D,tex[i])}
 gl.activeTexture(active);gl.bindVertexArray(vao);gl.useProgram(prior||program);gl.depthMask(mask);for(const [k,v]of caps)v?gl.enable(k):gl.disable(k);
}
let qa1030ID=0,qa1030Seq=[],qa1030History=[],qa1030Active=false,qa1030Target=null,qa1030Triangles=[],qa1030DepthInfo=[];
const qa1030Draw=gl.drawElements.bind(gl),qa1030DA=gl.drawArrays.bind(gl),qa1030Loc=new WeakMap();
function qa1030Before(kind,a){if(!qa1030Active)return;const p=gl.getParameter(gl.CURRENT_PROGRAM);let l=qa1030Loc.get(p);if(l===undefined){l={color:gl.getUniformLocation(p,'qa1030Color'),mode:gl.getUniformLocation(p,'qa1030Mode')};qa1030Loc.set(p,l)}if(l.color===null||l.mode===null)throw Error('ID uniform missing in '+kind);
 const id=++qa1030ID;if(id>=3375)throw Error('draw ID exceeds code range');const rgb=[id%15,Math.floor(id/15)%15,Math.floor(id/225)].map(x=>(16*x+8)/255);gl.uniform3fv(l.color,rgb);gl.uniform1f(l.mode,1);qa1030Seq.push({id,kind,args:a.slice(0,4)});
}
gl.drawElements=function(...a){qa1030Before('elements',a);
 if(!qa1030Active||!qa1030Target)return qa1030Draw(...a);
 if(qa1030ID!==qa1030Target.draw)return;
 if(a[0]!==gl.TRIANGLES||a[1]%3!==0)throw Error('target not TRIANGLES');
 const n=a[1],type=a[2],bytes=type===gl.UNSIGNED_INT?4:type===gl.UNSIGNED_SHORT?2:1,arr=type===gl.UNSIGNED_INT?new Uint32Array(n):type===gl.UNSIGNED_SHORT?new Uint16Array(n):new Uint8Array(n);
 gl.getBufferSubData(gl.ELEMENT_ARRAY_BUFFER,a[3],arr);
 const p=gl.getParameter(gl.CURRENT_PROGRAM),l=qa1030Loc.get(p),found=[];
 for(let j=0;j<n;j+=3){const group=qa1030Target.vertices.indexOf(arr[j+2]);if(group>=0)found.push({triangle:j/3,indices:Array.from(arr.subarray(j,j+3)),group})}
 if(!found.length||new Set(found.map(x=>x.group)).size!==qa1030Target.vertices.length)throw Error('target group missing');
 const prev=gl.getParameter(gl.DEPTH_FUNC),mask=gl.getParameter(gl.DEPTH_WRITEMASK),enabled=gl.isEnabled(gl.DEPTH_TEST);gl.enable(gl.DEPTH_TEST);gl.depthMask(true);if(qa1030Target.depth==='LESS')gl.depthFunc(gl.LESS);else if(qa1030Target.depth==='LEQUAL')gl.depthFunc(gl.LEQUAL);else throw Error('depth mode');
 try{for(const t of qa1030Target.reverse?found.slice().reverse():found){gl.uniform3fv(l.color,t.group===0?[248/255,8/255,8/255]:[8/255,248/255,8/255]);qa1030Draw(gl.TRIANGLES,3,type,a[3]+t.triangle*3*bytes)}}finally{gl.depthFunc(prev);gl.depthMask(mask);if(!enabled)gl.disable(gl.DEPTH_TEST)}
 qa1030Triangles.push(found);qa1030DepthInfo.push({mode:qa91Mode,depthBits:gl.getParameter(gl.DEPTH_BITS),samples:gl.getParameter(gl.SAMPLES),originalDepthFunc:prev,originalDepthMask:mask});
};
gl.drawArrays=function(...a){qa1030Before('arrays',a);if(!qa1030Active||!qa1030Target)return qa1030DA(...a)};
const qa91Scene0=drawScene;
function qa91Scene(){qa1030ID=0;qa1030Seq=[];qa1030Active=true;try{return qa91Scene0()}finally{qa1030Active=false;qa1030History.push(qa1030Seq)}}

drawScene=function(){
 if(qa91Mode==='ordinary'||SOFTWARE||!(gl instanceof WebGL2RenderingContext)||!v572Moving){qa91Shift=[0,0];qa91Correct=0;qa91Size=[canvas.width,canvas.height];qa91Uniforms(gl.getParameter(gl.CURRENT_PROGRAM));qa91Stats={mode:'ordinary',mask:qa95Mask};if(qa95Mask===null)gl.disable(gl.SAMPLE_COVERAGE);else{gl.enable(gl.SAMPLE_COVERAGE);gl.sampleCoverage(qa95Mask[0],qa95Mask[1])}return qa91Scene()}
 gl.disable(gl.SAMPLE_COVERAGE);const w=canvas.width,h=canvas.height,B=qa91Ensure(w,h);qa91Stats={mode:qa91Mode,hits:0,misses:0,bytes:B.bytes,sampleCount:4,w,h};let hi0=highlightDrawn,hi=0;qa91Size=[w,h];
 try{
  for(let i=0;i<4;i++){
   qa91Shift=[.5-qa91Points[i][0],.5-qa91Points[i][1]];qa91Correct=1;qa91Uniforms(gl.getParameter(gl.CURRENT_PROGRAM));
   gl.bindFramebuffer(gl.FRAMEBUFFER,B.work[i].f);gl.viewport(0,0,w,h);highlightDrawn=hi0;
   window.__qa91TorsoHook=qa91Mode==='cache'?()=>qa91Torso(i,B.work[i]):null;qa91Scene();hi=highlightDrawn;window.__qa91TorsoHook=null;
  }
  qa91Shift=[0,0];qa91Correct=0;qa91Uniforms(gl.getParameter(gl.CURRENT_PROGRAM));qa91Present(B);
 }finally{window.__qa91TorsoHook=null;gl.bindFramebuffer(gl.FRAMEBUFFER,null);highlightDrawn=hi;qa91Shift=[0,0];qa91Correct=0;qa91Uniforms(gl.getParameter(gl.CURRENT_PROGRAM))}
};
window.__qa91={target(t){qa1030Target=t;qa1030Triangles=[];qa1030DepthInfo=[]},triangles(){return qa1030Triangles},depthInfo(){return qa1030DepthInfo},idHistory(){const h=qa1030History;qa1030History=[];return h},mode(m,round=false){if(!['ordinary','direct','cache'].includes(m))throw Error('mode');qa91Mode=m;qa91Round=round},mask(m){qa95Mask=m},snap(s){qa93Snap=s},samples(){const B=qa91Buffers;if(!B)throw Error('no sample buffers');let p=gl.getParameter(gl.FRAMEBUFFER_BINDING);const data=[];try{for(const f of B.work){gl.bindFramebuffer(gl.FRAMEBUFFER,f.f);let raw=new Uint8Array(B.w*B.h*4);gl.readPixels(0,0,B.w,B.h,gl.RGBA,gl.UNSIGNED_BYTE,raw);if(gl.getError())throw Error('sample read error');let chunks=[];for(let i=0;i<raw.length;i+=16384)chunks.push(String.fromCharCode(...raw.subarray(i,i+16384)));data.push(btoa(chunks.join('')))}}finally{gl.bindFramebuffer(gl.FRAMEBUFFER,p)}return {w:B.w,h:B.h,data}},subpixel(){return gl.getParameter(gl.SUBPIXEL_BITS)},moving(on){v572Moving=!!on},status(){return {stats:qa91Stats,moving:v572Moving,backend:v73Renderer?.backend,reason:v73Renderer?.reason,angle:settings.elev}},elev(e){$('elev').value=String(e);update();request();}};

window.__qa95Synthetic=()=>{
 const cv=document.createElement('canvas');cv.width=8;cv.height=8;const g=cv.getContext('webgl2',{antialias:true,alpha:false,preserveDrawingBuffer:true,depth:true});if(!g)throw Error('synthetic gl2');
 const sh=(t,src)=>{const s=g.createShader(t);g.shaderSource(s,src);g.compileShader(s);if(!g.getShaderParameter(s,g.COMPILE_STATUS))throw Error(g.getShaderInfoLog(s));return s};
 const pr=g.createProgram();g.attachShader(pr,sh(g.VERTEX_SHADER,'#version 300 es\nin vec2 p;void main(){gl_Position=vec4(p,0.,1.);}'));g.attachShader(pr,sh(g.FRAGMENT_SHADER,'#version 300 es\nprecision highp float;uniform vec3 col;out vec4 color;void main(){color=vec4(col,1.);}'));g.linkProgram(pr);g.useProgram(pr);
 const vb=g.createBuffer();g.bindBuffer(g.ARRAY_BUFFER,vb);let l=g.getAttribLocation(pr,'p');g.enableVertexAttribArray(l);g.vertexAttribPointer(l,2,g.FLOAT,false,0,0);const loc=g.getUniformLocation(pr,'col');
 const pts=[[.375,.125],[.875,.375],[.125,.625],[.625,.875]],colors=[[1,0,0],[0,1,0],[0,0,1],[1,1,1]],masks=[null,[0,false],[.25,false],[.5,false],[.75,false],[1,false],[.25,true],[.5,true],[.75,true]],rows=[];
 g.viewport(0,0,8,8);g.disable(g.BLEND);g.disable(g.DEPTH_TEST);g.disable(g.CULL_FACE);g.disable(g.DITHER);
 for(const m of masks){
  g.clearColor(0,0,0,1);g.clear(g.COLOR_BUFFER_BIT|g.DEPTH_BUFFER_BIT);if(m){g.enable(g.SAMPLE_COVERAGE);g.sampleCoverage(...m)}else g.disable(g.SAMPLE_COVERAGE);
  for(let k=0;k<4;k++){const [x,y]=pts[k],arr=[];for(let py=1;py<=5;py++)for(let px=1;px<=5;px++){const a=px+x-.085,b=px+x+.085,c=py+y-.085,d=py+y+.085;arr.push(a,c,b,c,b,d,a,c,b,d,a,d)}const nd=arr.map(v=>v/4-1);g.bufferData(g.ARRAY_BUFFER,new Float32Array(nd),g.STATIC_DRAW);g.uniform3fv(loc,colors[k]);g.drawArrays(g.TRIANGLES,0,nd.length/2)}
  const pixels=new Uint8Array(8*8*4);g.readPixels(0,0,8,8,g.RGBA,g.UNSIGNED_BYTE,pixels);rows.push({mask:m,pixels:Array.from({length:25},(_,i)=>Array.from(pixels.subarray(4*((1+Math.floor(i/5))*8+1+i%5),4*((1+Math.floor(i/5))*8+2+i%5))).slice(0,3)),error:g.getError()})
 }return {samples:g.getParameter(g.SAMPLES),attrs:g.getContextAttributes(),rows}
};

/* Independent depth threshold probe. Only color clears, no depth writes.
   Native prefix/complement masks recover selected sample difference.
   Direct single-sample FBO is measured after separate same-model render.
   Coordinates are PNG top-left to GL bottom-left. */
let qa1100ProbeProgram=null,qa1100ProbeVAO=null;
function qa1100ProbeInit(){
 if(qa1100ProbeProgram)return;
 const shader=(kind,src)=>{const s=gl.createShader(kind);gl.shaderSource(s,src);gl.compileShader(s);if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));return s};
 const vs=shader(gl.VERTEX_SHADER,'#version 300 es\nvoid main(){vec2 p=gl_VertexID==0?vec2(-1.,-1.):gl_VertexID==1?vec2(3.,-1.):vec2(-1.,3.);gl_Position=vec4(p,0.,1.);}');
 const fs=shader(gl.FRAGMENT_SHADER,'#version 300 es\nprecision highp float;uniform highp float q;out vec4 color;void main(){gl_FragDepth=q;color=vec4(240./255.,0.,0.,1.);}');
 qa1100ProbeProgram=gl.createProgram();gl.attachShader(qa1100ProbeProgram,vs);gl.attachShader(qa1100ProbeProgram,fs);gl.linkProgram(qa1100ProbeProgram);if(!gl.getProgramParameter(qa1100ProbeProgram,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(qa1100ProbeProgram));gl.deleteShader(vs);gl.deleteShader(fs);qa1100ProbeVAO=gl.createVertexArray();
}
window.__qa91.probe=function(mode,t,codes){
 if(!['ordinary','direct'].includes(mode))throw Error('probe mode');
 qa91Mode=mode;qa95Mask=null;qa1030Target=t;qa1030Triangles=[];qa1030DepthInfo=[];v572Moving=true;render();gl.finish();
 if(gl.getError())throw Error('render before probe');qa1100ProbeInit();
 const f0=gl.getParameter(gl.FRAMEBUFFER_BINDING),p=gl.getParameter(gl.CURRENT_PROGRAM),vao=gl.getParameter(gl.VERTEX_ARRAY_BINDING),view=gl.getParameter(gl.VIEWPORT),box=gl.getParameter(gl.SCISSOR_BOX),clear=gl.getParameter(gl.COLOR_CLEAR_VALUE),dm=gl.getParameter(gl.DEPTH_WRITEMASK),df=gl.getParameter(gl.DEPTH_FUNC),cm=gl.getParameter(gl.COLOR_WRITEMASK),sv=gl.getParameter(gl.SAMPLE_COVERAGE_VALUE),si=gl.getParameter(gl.SAMPLE_COVERAGE_INVERT),caps=[gl.DEPTH_TEST,gl.BLEND,gl.CULL_FACE,gl.DITHER,gl.SCISSOR_TEST,gl.SAMPLE_COVERAGE,gl.SAMPLE_ALPHA_TO_COVERAGE].map(k=>[k,gl.isEnabled(k)]);
 const out=[];try{
  const fb=mode==='ordinary'?null:qa91Buffers.work[t.k].f;gl.bindFramebuffer(gl.FRAMEBUFFER,fb);
  const w=canvas.width,h=canvas.height,x=t.x,y=h-1-t.y;
  const bits=gl.getParameter(gl.DEPTH_BITS),samples=gl.getParameter(gl.SAMPLES);
  gl.viewport(0,0,w,h);gl.enable(gl.SCISSOR_TEST);gl.scissor(x,y,1,1);gl.enable(gl.DEPTH_TEST);gl.disable(gl.BLEND);gl.disable(gl.CULL_FACE);gl.disable(gl.DITHER);gl.disable(gl.SAMPLE_ALPHA_TO_COVERAGE);gl.depthMask(false);gl.colorMask(true,true,true,true);gl.clearColor(0,0,0,1);gl.useProgram(qa1100ProbeProgram);gl.bindVertexArray(qa1100ProbeVAO);
  const q=gl.getUniformLocation(qa1100ProbeProgram,'q'),pix=new Uint8Array(4);
  const read=(code,func,coverage,invert)=>{
   gl.disable(gl.SAMPLE_COVERAGE);gl.clear(gl.COLOR_BUFFER_BIT);gl.depthFunc(func==='LESS'?gl.LESS:gl.LEQUAL);
   if(mode==='ordinary'){gl.enable(gl.SAMPLE_COVERAGE);gl.sampleCoverage(coverage,invert)}
   gl.uniform1f(q,code/16777215);qa1030DA(gl.TRIANGLES,0,3);gl.readPixels(x,y,1,1,gl.RGBA,gl.UNSIGNED_BYTE,pix);
   if(gl.getError())throw Error('threshold probe error');return Array.from(pix)
  };
  for(const code of codes)for(const func of ['LESS','LEQUAL']){
   if(mode==='ordinary'){const a=read(code,func,t.k/4,false),b=read(code,func,(t.k+1)/4,false),c=read(code,func,t.k/4,true),d=read(code,func,(t.k+1)/4,true);
    out.push({code,func,a,b,c,d,deltaPrefix:b[0]-a[0],deltaComplement:c[0]-d[0]})
   }else out.push({code,func,pixel:read(code,func,1,false)})
  }
  return {mode,bits,samples,w,h,target:t,rows:out,triangles:qa1030Triangles,drawSequence:qa1030History.at(-1)}
 }finally{gl.bindFramebuffer(gl.FRAMEBUFFER,f0);gl.viewport(...view);gl.scissor(...box);gl.clearColor(...clear);gl.depthMask(dm);gl.depthFunc(df);gl.colorMask(...cm);gl.sampleCoverage(sv,si);for(const [k,v]of caps)v?gl.enable(k):gl.disable(k);gl.bindVertexArray(vao);gl.useProgram(p||program)}
};
