// Optional normal-renderer hook, embedded only by the opt-in preview build.
const v77TrapRange=Number(document.getElementById('normalTrapEnable').dataset.range||9);
const v77Trap12=v77TrapRange===12||v77TrapRange===15;
let v77TrapRef=null,v77TrapGate=null,v77TrapCache=null,v77TrapEpoch=0,v77TrapRendered=false;
function v77TrapRelease(){
 if(v77TrapCache){v76DeleteGeometry(v77TrapCache.g);v77TrapCache=null;}
}
function v77TrapStatus(s){
 const target=$('normalTrapStatus');
 if(target.textContent!==s)target.textContent=s;
}
function v77TrapPose(side){
 if(!v77TrapRef||!$('normalTrapEnable').checked||!realReady||SOFTWARE||
    side!=='right'||!settings.sync||!realPose.clavicle)return null;
 const {elev,plane,axial}=settings,neck=v73NeckAngleValue();
 const p=shoulderPoseFor(elev,plane,axial,settings.sync);
 return v77TrapGate({side,elev,plane,axial,neck,scale:atlasScale,
   backend:p.diagnostics.backend,signature:v76ShoulderModel().field?.signature,
   calibrated:p.bones.clavicle,actual:v58Anchor('clavicle'),
   calibratedScapula:p.bones.scapula,actualScapula:v77Trap12&&realPose.scapula?v58Anchor('scapula'):null},v77TrapRange)?elev:null;
}
function v77TrapGeometry(side){
 const angle=v77TrapPose(side);
 if(angle===null)return null;
 if(v77TrapCache?.angle===angle)return v77TrapCache.g;
 const data=v77TrapRef.geometry(angle),g=gpu(mesh(data.vertices,data.indices));
 v77TrapRelease();v77TrapCache={angle,g};
 return g;
}
function v77TrapSuppress(spec,side){
 return v77Trap12&&!!v77TrapRef&&$('normalTrapEnable').checked&&side==='right'&&
        spec.id==='v59TrapUpper'&&v73Enabled()&&v77TrapPose(side)===null;
}
function v77TrapDraw(spec){
 if(spec.id!=='v59TrapUpper'||v56DrawMirror||!v73Enabled())return false;
 try{
  const g=v77TrapGeometry('right');if(!g)return v77TrapSuppress(spec,'right');
  gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);
  v77TrapRendered=true;return true;
 }catch(e){v77TrapRelease();return v77Trap12;}
}
function v77TrapBounds(spec,side){
 if(spec.id!=='v59TrapUpper'||!v73Enabled())return null;
 const angle=v77TrapPose(side);
 return angle===null?null:v77TrapRef.geometry(angle).box;
}
function v77TrapFinishFrame(){
 v77TrapUpdatePresets();
 if(!v77TrapRef||!$('normalTrapEnable').checked)return;
 if(!v77TrapRendered)v77TrapRelease();
 v77TrapStatus(v77TrapRendered?'右の僧帽筋上部：検証済み形状':v77Trap12?'試験範囲外または非表示：右の僧帽筋上部の試験表示を停止':'通常の形状：対応する姿勢または表示条件の範囲外');
}
function v77TrapUpdatePresets(){
 if(!v77Trap12)return;
 const active=!!v77TrapRef&&$('normalTrapEnable').checked;
 const angle=active&&Number.isFinite(settings.elev)?settings.elev:null;
 const target=$('trap12ActualAngle');
 const label=angle===null?'挙上角度：未使用':'挙上角度：'+angle+'°';
 if(target.textContent!==label)target.textContent=label;
 for(const button of $('trap12CheckAngles').querySelectorAll('button')){
  button.disabled=!active;
  const state=String(angle!==null&&Number(button.dataset.trap12Angle)===angle);
  if(button.getAttribute('aria-pressed')!==state)button.setAttribute('aria-pressed',state);
 }
}
if(v77Trap12)$('trap12CheckAngles').addEventListener('click',e=>{
 const button=e.target.closest('button[data-trap12-angle]');
 if(!button||button.disabled||!v77TrapRef||!$('normalTrapEnable').checked)return;
 const angle=Number(button.dataset.trap12Angle);
 if(![0,8,9,10,11,12,13,14,15].includes(angle)||angle>v77TrapRange)return;
 const slider=$('elev');slider.value=String(angle);
 slider.dispatchEvent(new Event('input',{bubbles:true}));
 slider.dispatchEvent(new Event('change',{bubbles:true}));
});
window.__labNormalTrapReference=()=>({enabled:$('normalTrapEnable').checked,
 loaded:!!v77TrapRef,rangeMax:v77TrapRange,suppressed:v77TrapSuppress({id:'v59TrapUpper'},'right'),rendered:v77TrapRendered,angle:v77TrapCache?.angle??null,productAccepted:false});
$('normalTrapEnable').addEventListener('change',async()=>{
 const epoch=++v77TrapEpoch;
 if(!$('normalTrapEnable').checked){
  v77TrapRelease();v77TrapRendered=false;v77TrapStatus('未使用');v77TrapUpdatePresets();request();return;
 }
 if(SOFTWARE){$('normalTrapEnable').checked=false;v77TrapStatus('通常描画：WebGLが必要');return;}
 v77TrapStatus('検証済みの形状を読み込み中');
 try{
  if(!v77TrapRef){
   const m=await import('./engine/experimental/trap-lab-reference.mjs');
   const ref=await m.loadTrapLabReference(new URL('./research/trap-preview/data/',location.href),v77TrapRange);
   if(epoch!==v77TrapEpoch)return;
   v77TrapRef=ref;v77TrapGate=m.eligibleTrapPose;
  }
  if(epoch!==v77TrapEpoch)return;
  for(const id of ['v56Back','v59TrapUpper'])if(!$(id).checked){$(id).checked=true;$(id).dispatchEvent(new Event('change'));}
  v77TrapStatus('読み込み完了');request();
 }catch(e){
  if(epoch!==v77TrapEpoch)return;
  $('normalTrapEnable').checked=false;v77TrapStatus('通常描画：参照データを取得できませんでした');request();
 }
});
