/* Research: actual low endpoint -> native fine high refinement, never
   synchronously draw ordinary high on that release. Retain scaled low
   preview while refining; discard old high on a new actual pointer. */
let qa2100On=false,qa2100Pending=null,qa2100Timer=null,qa2100Seq=0,qa2100Events=[],qa2100PreviewFlag=false,qa2100Tex=null,qa2100Shader=null,qa2100VAO=null;
const qa2100BaseRender=render,qa2100BaseDraw=drawScene,qa2100BaseFinish=v572FinishInteraction,qa2100BaseActivity=v572Activity;
function qa2100Push(e){qa2100Events.push(e);if(qa2100Events.length>250)qa2100Events.shift()}
function qa2100Dispose(){if(qa2100Tex){gl.deleteTexture(qa2100Tex.tex);qa2100Tex=null}}
function qa2100Cancel(reason){
 if(qa2100Timer!==null){clearTimeout(qa2100Timer);qa2100Timer=null}
 if(qa2100Pending){const p=qa2100Pending;qa2100Push({kind:'cancel',reason,id:p.id,phase:p.phase,angle:p.angle,at:performance.now()});qa2100Pending=null;__qaFine.cancel()}
 qa2100Dispose();
}
function qa2100Make(){
 if(qa2100Shader)return;const mk=(kind,src)=>{let s=gl.createShader(kind);gl.shaderSource(s,src);gl.compileShader(s);if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));return s};
 const v=mk(gl.VERTEX_SHADER,'#version 300 es\nvoid main(){vec2 p=gl_VertexID==0?vec2(-1.,-1.):gl_VertexID==1?vec2(3.,-1.):vec2(-1.,3.);gl_Position=vec4(p,0.,1.);}'),f=mk(gl.FRAGMENT_SHADER,'#version 300 es\nprecision highp float;uniform highp sampler2D tex;uniform highp vec2 srcSize,dstSize;out vec4 frag;void main(){ivec2 p=ivec2(clamp(floor(gl_FragCoord.xy*srcSize/dstSize),vec2(0.),srcSize-1.));frag=texelFetch(tex,p,0);}');
 qa2100Shader=gl.createProgram();gl.attachShader(qa2100Shader,v);gl.attachShader(qa2100Shader,f);gl.linkProgram(qa2100Shader);if(!gl.getProgramParameter(qa2100Shader,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(qa2100Shader));gl.deleteShader(v);gl.deleteShader(f);qa2100VAO=gl.createVertexArray();
}
function qa2100Remember(raw,w,h){
 qa2100Dispose();const tex=gl.createTexture(),active=gl.getParameter(gl.ACTIVE_TEXTURE);gl.activeTexture(gl.TEXTURE0);const prior=gl.getParameter(gl.TEXTURE_BINDING_2D);gl.bindTexture(gl.TEXTURE_2D,tex);for(const [k,v]of [[gl.TEXTURE_MIN_FILTER,gl.NEAREST],[gl.TEXTURE_MAG_FILTER,gl.NEAREST],[gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE],[gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE]])gl.texParameteri(gl.TEXTURE_2D,k,v);gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,w,h,0,gl.RGBA,gl.UNSIGNED_BYTE,raw);gl.bindTexture(gl.TEXTURE_2D,prior);gl.activeTexture(active);if(gl.getError())throw Error('preview upload');qa2100Tex={tex,w,h};
}
function qa2100Preview(){
 if(!qa2100Tex)throw Error('low preview unavailable');qa2100Make();const q=qa2100Tex,prior=gl.getParameter(gl.CURRENT_PROGRAM),vao=gl.getParameter(gl.VERTEX_ARRAY_BINDING),active=gl.getParameter(gl.ACTIVE_TEXTURE),mask=gl.getParameter(gl.DEPTH_WRITEMASK),cm=Array.from(gl.getParameter(gl.COLOR_WRITEMASK)),caps=[gl.DEPTH_TEST,gl.BLEND,gl.CULL_FACE,gl.DITHER,gl.SCISSOR_TEST].map(k=>[k,gl.isEnabled(k)]);
 gl.bindFramebuffer(gl.FRAMEBUFFER,null);gl.viewport(0,0,canvas.width,canvas.height);gl.colorMask(true,true,true,true);gl.depthMask(true);gl.clear(gl.DEPTH_BUFFER_BIT);gl.depthMask(false);for(const [k]of caps)gl.disable(k);gl.activeTexture(gl.TEXTURE0);const old=gl.getParameter(gl.TEXTURE_BINDING_2D);gl.bindTexture(gl.TEXTURE_2D,q.tex);gl.useProgram(qa2100Shader);gl.bindVertexArray(qa2100VAO);gl.uniform1i(gl.getUniformLocation(qa2100Shader,'tex'),0);gl.uniform2f(gl.getUniformLocation(qa2100Shader,'srcSize'),q.w,q.h);gl.uniform2f(gl.getUniformLocation(qa2100Shader,'dstSize'),canvas.width,canvas.height);gl.drawArrays(gl.TRIANGLES,0,3);
 gl.bindTexture(gl.TEXTURE_2D,old);gl.activeTexture(active);gl.bindVertexArray(vao);gl.useProgram(prior||program);gl.depthMask(mask);gl.colorMask(...cm);for(const [k,v]of caps)v?gl.enable(k):gl.disable(k);if(gl.getError())throw Error('preview presentation');v56DrawMirror=false;v76NormalRendered=false;
}
drawScene=function(){if(qa2100PreviewFlag)return qa2100Preview();return qa2100BaseDraw()};
canvas.addEventListener('pointerdown',()=>{if(qa2100Pending){qa2100Cancel('next-pointer');v572Moving=true;request()}},true);
v572Activity=function(...args){if(qa2100Pending)qa2100Cancel('activity');return qa2100BaseActivity.apply(this,args)};
window.addEventListener('resize',()=>{if(qa2100Pending){qa2100Cancel('resize');v572Moving=false;request()}});
document.addEventListener('change',e=>{if(qa2100Pending&&(e.target instanceof HTMLInputElement||e.target instanceof HTMLSelectElement)){qa2100Cancel('controls');v572Moving=false;request()}},true);
function qa2100Valid(z){return z===qa2100Pending&&!pointers.size&&!v572Pending&&settings.elev===z.angle&&+$('elev').value===z.angle&&$('v572Quality').value==='auto'}
window.__qa1900Finish=function(e,hadElev,releaseStart){
 if(e.type==='lostpointercapture'&&qa2100Pending?.pointer===e.pointerId)return;
 if(qa2100Pending)qa2100Cancel('other-release');const test=hadElev&&e.isTrusted&&e.type==='pointerup'&&$('v572Quality').value==='auto'&&!pointers.size&&realReady;
 qa2100BaseFinish();if(!test||!qa2100On)return;
 if(!qaStageReady()){qa2100Push({kind:'fallback',reason:'ineligible-high',angle:settings.elev,requested:+$('elev').value,at:performance.now()});return}
 const z={id:++qa2100Seq,pointer:e.pointerId,angle:settings.elev,requested:+$('elev').value,plane:settings.plane,release:Number.isFinite(releaseStart)?releaseStart:performance.now(),phase:'low'};
 qa2100Pending=z;qa2100Push({kind:'release',...z,at:performance.now()});v572Moving=true;request()
};
render=function(){
 const z=qa2100Pending;if(z&&(z.phase==='startHigh'||z.phase==='fine')&&qa2100Valid(z)){
  // Render the actual high viewport and camera but only display a scaled copy
  // of the exact already-presented low endpoint. No synchronous high body draw.
  v572Moving=false;qa2100PreviewFlag=true;let result;try{result=qa2100BaseRender()}finally{qa2100PreviewFlag=false}
  if(z.phase==='startHigh'){
   z.phase='fine';qa2100Push({kind:'refine',id:z.id,angle:z.angle,at:performance.now()});__qaFine.run().then(f=>{
    if(z!==qa2100Pending||f.aborted||!f.presented){qa2100Push({kind:'fine-discard',id:z.id,angle:z.angle,aborted:!!f.aborted,presented:!!f.presented,at:performance.now(),times:f.times,requested:f.requested});if(z===qa2100Pending){qa2100Push({kind:'fallback',reason:'fine-incomplete',angle:settings.elev,requested:+$('elev').value,at:performance.now()});qa2100Cancel('fine-incomplete');v572Moving=false;request()}return}
    const at=performance.now(),rec={kind:'frame',stage:'high',id:z.id,angle:f.angle,requested:f.requested,plane:settings.plane,pose:{...v56ReadPose()},camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom},w:f.w,h:f.h,sha:f.sha,png:f.png,ready:true,err:f.err,moving:false,releaseMs:at-z.release,frameMs:f.total,maxSlice:f.maxStage,at,draws:f.draws,beats:f.beats};
    qa2100Push(rec);qa2100Pending=null;qa2100Dispose()
   }).catch(err=>{qa2100Push({kind:'fine-error',id:z.id,error:String(err),at:performance.now()});if(z===qa2100Pending){qa2100Push({kind:'fallback',reason:'fine-error',angle:settings.elev,requested:+$('elev').value,at:performance.now()});qa2100Cancel('fine-error');v572Moving=false;request()}})
  }return result
 }
 const t=performance.now(),result=qa2100BaseRender();if(!z||z!==qa2100Pending||z.phase!=='low'||!v572Moving||!qa2100Valid(z))return result;
 gl.finish();const done=performance.now(),w=canvas.width,h=canvas.height,raw=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);const rec={kind:'frame',stage:'low',id:z.id,angle:settings.elev,requested:+$('elev').value,plane:settings.plane,pose:{...v56ReadPose()},camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom},w,h,err:gl.getError(),moving:true,releaseMs:done-z.release,frameMs:done-t,at:done,ready:false,png:canvas.toDataURL('image/png')};
 qa2100Push(rec);qa2100Remember(raw,w,h);crypto.subtle.digest('SHA-256',raw).then(v=>{rec.sha=Array.from(new Uint8Array(v),b=>b.toString(16).padStart(2,'0')).join('');rec.ready=true});
 z.phase='waiting';qa2100Timer=setTimeout(()=>{qa2100Timer=null;if(!qa2100Valid(z))return;z.phase='startHigh';v572Moving=false;request()},600);return result
};
window.__qa1900={reset(on){qa2100Cancel('reset');qa2100On=!!on;qa2100Events=[];qa2100Seq=0;v572Moving=false;request()},
 reference(pose){qa2100Cancel('reference');for(const [k,v]of Object.entries(pose)){const e=$(k);if(!e)continue;if(typeof v==='boolean')e.checked=v;else e.value=String(v)}v572Pending=false;update();v572Moving=true;return {pose:{...v56ReadPose()},camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom}}},
 state(){return {pending:qa2100Pending?{...qa2100Pending}:null,events:qa2100Events.map(({png,...e})=>e),angle:settings.elev,moving:v572Moving}},
 frame(id,stage){return qa2100Events.find(e=>e.kind==='frame'&&e.id===id&&e.stage===stage)||null}};
