
let qaGuardEvents=[];
const qaGuardOriginal=v572FitIfNeeded;
v572FitIfNeeded=function(){const before={zoom:state.zoom,target:[...state.target],checked:$('v572Fit').checked,manual:v572ManualFraming,elev:settings.elev};const result=qaGuardOriginal();qaGuardEvents.push({before,result,after:{zoom:state.zoom,target:[...state.target],checked:$('v572Fit').checked,manual:v572ManualFraming,elev:settings.elev},at:performance.now()});return result};
function qaGuardTip(){
 const b=handReady&&settings.hand?boneCenter('iDist'):poseCheck?.radialWristNow||poseCheck?.EL;
 if(!b)return null;
 const point=v56Side==='left'?v56Reflect(b):b,z=[Math.sin(state.yaw)*Math.cos(state.pitch),Math.sin(state.pitch),Math.cos(state.yaw)*Math.cos(state.pitch)],x=norm(cross([0,1,0],z)),y=cross(z,x),d=sub(point,state.target),r=canvas.getBoundingClientRect(),s=Math.max(1,r.height)/Math.max(.01,state.zoom),px=r.left+r.width/2+dot(d,x)*s,py=r.top+r.height/2-dot(d,y)*s;
 return {px,py,outside:px<Math.max(0,r.left)||px>Math.min(innerWidth,r.right)||py<Math.max(0,r.top)||py>Math.min(innerHeight,r.bottom),hand:handReady&&settings.hand};
}
function qaGuardFinalFeedback(){
 const tip=qaGuardTip(),label=tip?.hand?'手':'腕';
 feedbackJoint('肩：挙上 '+$('elev').value+'° ／前方 '+$('plane').value+'°'+(tip?.outside?'（'+label+'が画面外）':''),false)
}
window.__qaGuard={
 optIn(on){
  $('v572Fit').checked=on;$('v572Fit').dispatchEvent(new Event('change',{bubbles:true}));render();gl.finish();return this.meta()
 },
 reset(){qaGuardEvents=[];__qaCap.reset()},
 meta(){return {...__qaCap.meta(),tip:qaGuardTip(),toast:$('jointFeedback').textContent,toastVisible:$('jointFeedback').classList.contains('visible'),manual:v572ManualFraming,guardEvents:qaGuardEvents.slice()}},
 zoom(){const a=this.meta();$('edgeQuickZoomIn').click();render();gl.finish();return {before:a,after:this.meta()}}
};
