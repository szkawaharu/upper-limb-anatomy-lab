/* Capture the actually rendered ordinary fallback frame before its browser
presentation buffer is lost. No extra render request from the probe. */
let qa2200FallbackArmed=null,qa2200FallbackRows=[];
const qa2200FallbackRender=render;
render=function(){
 const out=qa2200FallbackRender(),a=qa2200FallbackArmed;
 if(a&&!v572Moving&&!v572Pending&&!qa2100Pending&&settings.elev===a.angle&&canvas.width>=700){
  const events=qa2100Events.filter(e=>e.at>=a.at&&(e.kind==='fallback'||e.kind==='cancel'));if(events.length){
   qa2200FallbackArmed=null;gl.finish();const w=canvas.width,h=canvas.height,raw=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);const e={tag:a.tag,angle:settings.elev,requested:+$('elev').value,pose:{...v56ReadPose()},camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom},w,h,err:gl.getError(),events,ready:false,at:performance.now(),png:canvas.toDataURL('image/png')};qa2200FallbackRows.push(e);crypto.subtle.digest('SHA-256',raw).then(v=>{e.sha=Array.from(new Uint8Array(v),b=>b.toString(16).padStart(2,'0')).join('');e.ready=true})
  }
 }
 return out
};
window.__qaFallbackProbe={arm(tag,angle){qa2200FallbackArmed={tag,angle,at:performance.now()}},get(tag){return qa2200FallbackRows.find(x=>x.tag===tag)},rows(){return qa2200FallbackRows.map(({png,...x})=>x)}};
