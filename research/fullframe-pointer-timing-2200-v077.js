/* Research-only timing instrumentation. No input replacement or geometry
change. Capture trusted pointer dispatch vs completed handlers, actual
render/update spans and cache events. Do not force the input timestamps. */
let qa2200Rows=[],qa2200Seq=0,qa2200Begins=new Map();
function qa2200Push(r){qa2200Rows.push(r);if(qa2200Rows.length>1600)qa2200Rows.shift()}
for(const name of ['pointerdown','pointermove','pointerup','pointercancel','lostpointercapture']){
 canvas.addEventListener(name,e=>{if(!e.isTrusted)return;const id=++qa2200Seq,t=performance.now();qa2200Begins.set(e,{id,t});qa2200Push({kind:'pointer-start',id,type:e.type,at:t,eventStamp:e.timeStamp,dispatchDelay:t-e.timeStamp,angle:settings.elev,request:+$('elev').value,dirty,moving:v572Moving})},true);
 canvas.addEventListener(name,e=>{const a=qa2200Begins.get(e);if(!a)return;const t=performance.now();qa2200Begins.delete(e);qa2200Push({kind:'pointer-end',id:a.id,type:e.type,at:t,handlerMs:t-a.t,angle:settings.elev,request:+$('elev').value,moving:v572Moving,dirty})});
}
const qa2200Render=render,qa2200Update=update;
render=function(){const t=performance.now(),a=settings.elev,m=v572Moving;const r=qa2200Render();qa2200Push({kind:'render',at:t,end:performance.now(),ms:performance.now()-t,angle:a,requested:+$('elev').value,moving:m,w:canvas.width,h:canvas.height});return r};
update=function(){const t=performance.now(),a=settings.elev,r=qa2200Update();qa2200Push({kind:'update',at:t,end:performance.now(),ms:performance.now()-t,from:a,angle:settings.elev,moving:v572Moving});return r};
window.__qaTiming2200={reset(){qa2200Rows=[];qa2200Begins.clear();qa2200Seq=0},rows(){return qa2200Rows.slice()},status(){return {dirty,pending:v572Pending,moving:v572Moving,angle:settings.elev,requested:+$('elev').value,w:canvas.width,h:canvas.height}},
 async settled(){for(let i=0;i<3;i++)await new Promise(r=>requestAnimationFrame(r));return this.status()}
};
