
let qaGuardEvents=[];
const qaGuardOriginal=v572FitIfNeeded;
v572FitIfNeeded=function(){const before={zoom:state.zoom,target:[...state.target],checked:$('v572Fit').checked,manual:v572ManualFraming,elev:settings.elev};const result=qaGuardOriginal();qaGuardEvents.push({before,result,after:{zoom:state.zoom,target:[...state.target],checked:$('v572Fit').checked,manual:v572ManualFraming,elev:settings.elev},at:performance.now()});return result};
window.__qaGuard={
 optIn(on){
  $('v572Fit').checked=on;$('v572Fit').dispatchEvent(new Event('change',{bubbles:true}));render();gl.finish();return this.meta()
 },
 reset(){qaGuardEvents=[];__qaCap.reset()},
 meta(){return {...__qaCap.meta(),tip:v77ShoulderTip(),toast:$('jointFeedback').textContent,toastVisible:$('jointFeedback').classList.contains('visible'),manual:v572ManualFraming,guardEvents:qaGuardEvents.slice()}},
 clip(){const b=$('edgeQuickFit'),r=b.getBoundingClientRect(),cs=getComputedStyle(b,'::after');return {status:b.dataset.clipStatus||'',title:b.title,aria:b.getAttribute('aria-label'),content:cs.content,display:cs.display,position:cs.position,rect:[r.left,r.top,r.right,r.bottom],viewport:[innerWidth,innerHeight],tip:v77ShoulderTip(),side:v56Side,elev:settings.elev,toastVisible:$('jointFeedback').classList.contains('visible')}}, 
 async noOpStatus(){const btn=$('edgeQuickFit');let n=0;const mo=new MutationObserver(x=>n+=x.length);mo.observe(btn,{attributes:true});for(let i=0;i<20;i++)v77ShoulderPersistent();await new Promise(r=>setTimeout(r,0));mo.disconnect();return n},
 zoom(){const a=this.meta();$('edgeQuickZoomIn').click();render();gl.finish();return {before:a,after:this.meta()}}
};
