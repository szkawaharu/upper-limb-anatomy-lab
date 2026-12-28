/* Research-only progressive endpoint settle for actual trusted elevation gesture.
   Original finish applies exact requested pose/fit. Keep the same moving
   framebuffer for one exact endpoint frame, then refine on idle. Do not
   change source geometry or normal high-resolution rendering. */
let qa1900Enabled=false,qa1900Pending=null,qa1900Timer=null,qa1900Seq=0,qa1900Events=[];
const qa1900BaseFinish=v572FinishInteraction,qa1900BaseActivity=v572Activity,qa1900BaseRender=render;
function qa1900Push(e){qa1900Events.push(e);if(qa1900Events.length>200)qa1900Events.shift()}
function qa1900Cancel(reason){
 if(qa1900Timer!==null){clearTimeout(qa1900Timer);qa1900Timer=null}
 if(qa1900Pending){qa1900Push({kind:'cancel',reason,id:qa1900Pending.id,phase:qa1900Pending.phase,at:performance.now(),angle:qa1900Pending.angle});qa1900Pending=null}
}
canvas.addEventListener('pointerdown',()=>{if(qa1900Pending){qa1900Cancel('next-pointer');v572Moving=true;request()}},true);
v572Activity=function(...args){if(qa1900Pending)qa1900Cancel('activity');return qa1900BaseActivity.apply(this,args)};
window.addEventListener('resize',()=>{if(qa1900Pending){qa1900Cancel('resize');v572Moving=false;request()}});
document.addEventListener('change',e=>{if(qa1900Pending&&(e.target instanceof HTMLInputElement||e.target instanceof HTMLSelectElement)){qa1900Cancel('controls');v572Moving=false;request()}},true);
window.__qa1900Finish=function(e,hadElev,releaseStart){
 if(e.type==='lostpointercapture'&&qa1900Pending&&qa1900Pending.pointer===e.pointerId)return;
 if(qa1900Pending)qa1900Cancel('other-release');
 const test=hadElev&&e.isTrusted&&e.type==='pointerup'&&$('v572Quality').value==='auto'&&!pointers.size&&realReady;
 const t=Number.isFinite(releaseStart)?releaseStart:performance.now();qa1900BaseFinish();
 if(!test)return;
 const pending={id:++qa1900Seq,pointer:e.pointerId,angle:settings.elev,requested:+$('elev').value,plane:settings.plane,release:t,phase:qa1900Enabled?'low':'high',progressive:qa1900Enabled};
 qa1900Pending=pending;qa1900Push({kind:'release',...pending,at:performance.now()});
 if(qa1900Enabled)v572Moving=true;
 request();
};
render=function(){
 const z=qa1900Pending,t=performance.now();const result=qa1900BaseRender();
 if(!z||z!==qa1900Pending||pointers.size||v572Pending||settings.elev!==z.angle||+ $('elev').value!==z.angle)return result;
 const stage=z.phase;
 if(stage==='low'&&v572Moving||stage==='high'&&!v572Moving){
  // Synchronously complete the real frame before timing it. Diagnostic only;
  // both modes use the same barrier. Copy pixels before asynchronous hashing.
  gl.finish();const done=performance.now(),w=canvas.width,h=canvas.height,raw=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);
  const rec={kind:'frame',stage,id:z.id,angle:settings.elev,requested:+$('elev').value,plane:settings.plane,pose:{...v56ReadPose()},camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom},w,h,err:gl.getError(),moving:v572Moving,releaseMs:done-z.release,frameMs:done-t,at:done,ready:false,png:canvas.toDataURL('image/png')};
  qa1900Push(rec);crypto.subtle.digest('SHA-256',raw).then(v=>{rec.sha=Array.from(new Uint8Array(v),b=>b.toString(16).padStart(2,'0')).join('');rec.ready=true});
  if(stage==='low'){
   z.phase='waiting';qa1900Timer=setTimeout(()=>{qa1900Timer=null;if(qa1900Pending!==z||pointers.size||v572Pending||settings.elev!==z.angle||$('v572Quality').value!=='auto')return;z.phase='high';v572Moving=false;qa1900Push({kind:'refine',id:z.id,angle:z.angle,at:performance.now()});request()},600);
  }else qa1900Pending=null;
 }
 return result
};
window.__qa1900={reset(on){qa1900Cancel('reset');qa1900Enabled=!!on;qa1900Events=[];qa1900Seq=0;v572Moving=false;request()},
 reference(pose){qa1900Cancel('reference');for(const [k,v]of Object.entries(pose)){const e=$(k);if(!e)continue;if(typeof v==='boolean')e.checked=v;else e.value=String(v)}v572Pending=false;update();v572Moving=true;return {pose:{...v56ReadPose()},camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom}}},
 state(){return {pending:qa1900Pending?{...qa1900Pending}:null,events:qa1900Events.map(({png,...e})=>e),angle:settings.elev,moving:v572Moving}},
 frame(id,stage){return qa1900Events.find(e=>e.kind==='frame'&&e.id===id&&e.stage===stage)||null}};
