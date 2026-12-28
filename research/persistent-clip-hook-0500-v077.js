
let qaGuardEvents=[];
const qaGuardOriginal=v572FitIfNeeded;
v572FitIfNeeded=function(){const before={zoom:state.zoom,target:[...state.target],checked:$('v572Fit').checked,manual:v572ManualFraming,elev:settings.elev};const result=qaGuardOriginal();qaGuardEvents.push({before,result,after:{zoom:state.zoom,target:[...state.target],checked:$('v572Fit').checked,manual:v572ManualFraming,elev:settings.elev},at:performance.now()});return result};
function qaGuardTip(){
 const b=handReady&&settings.hand?boneCenter('iDist'):poseCheck?.radialWristNow||poseCheck?.EL;
 if(!b)return null;
 const point=v56Side==='left'?v56Reflect(b):b,z=[Math.sin(state.yaw)*Math.cos(state.pitch),Math.sin(state.pitch),Math.cos(state.yaw)*Math.cos(state.pitch)],x=norm(cross([0,1,0],z)),y=cross(z,x),d=sub(point,state.target),r=canvas.getBoundingClientRect(),s=Math.max(1,r.height)/Math.max(.01,state.zoom),px=r.left+r.width/2+dot(d,x)*s,py=r.top+r.height/2-dot(d,y)*s;
 return {px,py,outside:px<Math.max(0,r.left)||px>Math.min(innerWidth,r.right)||py<Math.max(0,r.top)||py>Math.min(innerHeight,r.bottom),hand:handReady&&settings.hand};
}
var qaGuardLastSide=null; // render() also runs during initial synchronous startup
function qaGuardPersistent(){
 const btn=$('edgeQuickFit'),tip=qaGuardLastSide===v56Side?qaGuardTip():null;
 const status=tip?.outside?(v56Side==='right'?'右':'左')+'肩 '+settings.elev+'°・'+(tip.hand?'手先':'腕先')+'が画面外':'';
 if(btn.dataset.clipStatus!==status){if(status)btn.dataset.clipStatus=status;else delete btn.dataset.clipStatus;
 btn.setAttribute('aria-label',status?status+'。モデル全体を画面に収める':'モデル全体を画面に収める');
 btn.title=status?'全体を表示：'+status:'全体を表示';}
}
function qaGuardFinalFeedback(){
 qaGuardLastSide=v56Side;qaGuardPersistent();
 const tip=qaGuardTip(),label=tip?.hand?'手':'腕';
 feedbackJoint('肩：挙上 '+$('elev').value+'° ／前方 '+$('plane').value+'°'+(tip?.outside?'（'+label+'が画面外）':''),false)
}
window.__qaGuard={
 optIn(on){
  $('v572Fit').checked=on;$('v572Fit').dispatchEvent(new Event('change',{bubbles:true}));render();gl.finish();return this.meta()
 },
 reset(){qaGuardEvents=[];__qaCap.reset()},
 meta(){return {...__qaCap.meta(),tip:qaGuardTip(),toast:$('jointFeedback').textContent,toastVisible:$('jointFeedback').classList.contains('visible'),manual:v572ManualFraming,guardEvents:qaGuardEvents.slice()}},
 clip(){const b=$('edgeQuickFit'),r=b.getBoundingClientRect(),cs=getComputedStyle(b,'::after');return {status:b.dataset.clipStatus||'',title:b.title,aria:b.getAttribute('aria-label'),content:cs.content,display:cs.display,position:cs.position,rect:[r.left,r.top,r.right,r.bottom],viewport:[innerWidth,innerHeight],tip:qaGuardTip(),side:v56Side,elev:settings.elev,toastVisible:$('jointFeedback').classList.contains('visible')}}, 
 zoom(){const a=this.meta();$('edgeQuickZoomIn').click();render();gl.finish();return {before:a,after:this.meta()}}
};
