/* Research only: reuse exact opaque static per-sample color/depth buffers at
   actual stopped device-pixel resolution across distinct ACTIVE-arm poses.
   No geometry reduction. Default high path remains intact. A high cache is
   expensive; cap the allocation, fallback and compare exact raw pixels. */
let qa2000Enabled=false,qa2000Method='cache',qa2000Round=false,qa2000Stats={hits:0,misses:0,fallback:0,frames:0};
const qa2000Base=drawScene,qa2000Limit=104*1024*1024;
function qa2000Eligible(){
 return qa2000Enabled&&!v572Moving&&!v572Pending&&!SOFTWARE&&realReady&&handReady&&v58Meshes.size===17&&v73HeadParts.size===22&&v57State.parts.length===79&&settings.scapulaDisplay==='opaque'&&!medicalFocus&&!highlightState.ids.size&&!highlightOnly&&!$('normalLevatorEnable').checked&&!$('rigAxes').checked&&!$('rigLandmarks').checked&&!$('rigAttachments').checked&&!$('rigSurface').checked&&!gl.isContextLost()&&canvas.width*canvas.height*96<=qa2000Limit;
}
drawScene=function(){
 if(!qa2000Eligible()){if(qa2000Enabled&&!v572Moving)qa2000Stats.fallback++;return qa2000Base()}
 // render() has already chosen the ordinary stopped framebuffer dimensions.
 // The flag only selects the existing per-sample drawScene hook here.
 const prior=v572Moving,mode=qa91Mode,round=qa91Round;v572Moving=true;qa91Mode=qa2000Method;qa91Round=qa2000Round;
 try{
  const r=qa2000Base();qa2000Stats.frames++;qa2000Stats.hits+=qa91Stats.hits||0;qa2000Stats.misses+=qa91Stats.misses||0;return r;
 }finally{v572Moving=prior;qa91Mode=mode;qa91Round=round}
};
window.__qa2000={mode(on,clear=false,method='cache',round=false){qa2000Enabled=!!on;qa2000Method=method;qa2000Round=round;if(clear){qa91Dispose();qaInactiveDispose();__qaInactive.mode(true);qa2000Stats={hits:0,misses:0,fallback:0,frames:0}}},
 status(){return {...qa2000Stats,eligible:qa2000Eligible(),torso:{...qa91Stats},inactive:__qaInactive.status(),bytes:(qa91Buffers?.bytes||0)+__qaInactive.status().bytes,limit:qa2000Limit}}
};
