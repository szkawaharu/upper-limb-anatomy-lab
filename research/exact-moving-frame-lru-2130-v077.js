/* Research: exact moving-frame LRU. No geometry, pose or resolution approximation.
   Replays only identical complete state and immutable source identity. */
let qa2130Enabled=false,qa2130Cache=new Map(),qa2130Bytes=0,qa2130Counter={hits:0,misses:0,uncacheable:0,evictions:0,copyErrors:0,copyFallback:0,copyErrorCodes:[]},qa2130Log=[];
const qa2130Base=drawScene,qa2130Limit=12*1024*1024;
function qa2130Eligible(){
 return qa2130Enabled&&v572Moving&&!v572Pending&&!SOFTWARE&&realReady&&handReady&&v58Meshes.size===17&&v73HeadParts.size===22&&v57State.parts.length===79&&settings.scapulaDisplay==='opaque'&&!medicalFocus&&!highlightState.ids.size&&!highlightOnly&&!$('normalLevatorEnable').checked&&!$('rigAxes').checked&&!$('rigLandmarks').checked&&!$('rigAttachments').checked&&!$('rigSurface').checked&&!gl.isContextLost()&&qa91Mode==='cache'&&canvas.width*canvas.height*4<=qa2130Limit;
}
function qa2130Key(){
 return JSON.stringify([qa1930Key(),qa91Mode,qa91Round,qa83Mode,qaInactiveEnabled,qa91Points,Array.from(gl.getContextAttributes()?Object.entries(gl.getContextAttributes()):[]),v56DrawMirror]);
}
function qa2130Clear(){for(const x of qa2130Cache.values())gl.deleteTexture(x.tex);qa2130Cache.clear();qa2130Bytes=0}
function qa2130Push(q){qa2130Log.push(q);if(qa2130Log.length>300)qa2130Log.shift()}
function qa2130Copy(key){
 const w=canvas.width,h=canvas.height,bytes=w*h*4,active=gl.getParameter(gl.ACTIVE_TEXTURE);gl.activeTexture(gl.TEXTURE0);
 const prior=gl.getParameter(gl.TEXTURE_BINDING_2D),tex=gl.createTexture();gl.bindTexture(gl.TEXTURE_2D,tex);
 for(const [k,v]of [[gl.TEXTURE_MIN_FILTER,gl.NEAREST],[gl.TEXTURE_MAG_FILTER,gl.NEAREST],[gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE],[gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE]])gl.texParameteri(gl.TEXTURE_2D,k,v);
 gl.copyTexImage2D(gl.TEXTURE_2D,0,gl.RGBA,0,0,w,h,0);const err=gl.getError();
 if(err){qa2130Counter.copyErrors++;qa2130Counter.copyErrorCodes.push(err);const raw=new Uint8Array(bytes);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);const e1=gl.getError();if(e1){gl.bindTexture(gl.TEXTURE_2D,prior);gl.activeTexture(active);gl.deleteTexture(tex);return false}gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,w,h,0,gl.RGBA,gl.UNSIGNED_BYTE,raw);const e2=gl.getError();if(e2){gl.bindTexture(gl.TEXTURE_2D,prior);gl.activeTexture(active);gl.deleteTexture(tex);return false}qa2130Counter.copyFallback++}
 gl.bindTexture(gl.TEXTURE_2D,prior);gl.activeTexture(active);
 while(qa2130Cache.size>=16||qa2130Bytes+bytes>qa2130Limit){const [k,q]=qa2130Cache.entries().next().value;gl.deleteTexture(q.tex);qa2130Cache.delete(k);qa2130Bytes-=q.bytes;qa2130Counter.evictions++}
 qa2130Cache.set(key,{tex,w,h,bytes,highlight:highlightDrawn});qa2130Bytes+=bytes;return true;
}
drawScene=function(){
 if(!qa2130Eligible()){if(qa2130Enabled&&v572Moving)qa2130Counter.uncacheable++;return qa2130Base()}
 const t=performance.now();v56RefreshOther();const key=qa2130Key(),q=qa2130Cache.get(key);
 if(q){qa2130Cache.delete(key);qa2130Cache.set(key,q);qa2130Counter.hits++;const out=qa1930Replay(q);qa2130Push({kind:'hit',angle:settings.elev,plane:settings.plane,ms:performance.now()-t,at:performance.now()});return out}
 qa2130Counter.misses++;const r=qa2130Base();const after=qa2130Key(),same=key===after&&gl.getParameter(gl.FRAMEBUFFER_BINDING)===null;const stored=same&&qa2130Copy(key);if(!stored)qa2130Counter.uncacheable++;
 qa2130Push({kind:'miss',angle:settings.elev,plane:settings.plane,stored,ms:performance.now()-t,at:performance.now()});return r;
};
window.__qaMoveFrame={
 mode(on,clear=false){qa2130Enabled=!!on;if(clear)qa2130Clear();qa2130Log=[];qa2130Counter={hits:0,misses:0,uncacheable:0,evictions:0,copyErrors:0,copyFallback:0,copyErrorCodes:[]}},
 status(){return {...qa2130Counter,count:qa2130Cache.size,bytes:qa2130Bytes,eligible:qa2130Eligible(),events:qa2130Log.slice()}},
 resetUI(){const el=$('muscleHighlightSelect');el.value='';el.dispatchEvent(new Event('change'));v56PoseBySide[v56Inactive()]={...v56PoseBySide[v56Inactive()],elev:0};v56Other.key=null;v73SetNeck(0);$('scapulaDisplay').value='opaque';update();},
 invalidate(which){if(which==='camera')state.yaw+=.11;else if(which==='inactive'){v56PoseBySide[v56Inactive()]={...v56PoseBySide[v56Inactive()],elev:35};v56Other.key=null}else if(which==='neck'){v73SetNeck(18)}else if(which==='highlight'){const el=$('muscleHighlightSelect');el.value='atlas:v60DeltMid';el.dispatchEvent(new Event('change'))}else if(which==='translucent'){$('scapulaDisplay').value='translucent';update()}v572Moving=true;request()}
};
