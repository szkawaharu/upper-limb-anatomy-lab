// Research-only per-call instrumentation; distinguishes JavaScript return,
// explicit completion fence and high DPI backing-store reallocations.
let qa0200Run=null,qa0200Frame=null;
function qa0200Measure(key,fn,args,ctx){
 if(!qa0200Frame)return Reflect.apply(fn,ctx,args);
 const t=performance.now();try{return Reflect.apply(fn,ctx,args)}finally{
  const q=qa0200Frame[key]||(qa0200Frame[key]={count:0,ms:0,max:0});
  const d=performance.now()-t;q.count++;q.ms+=d;q.max=Math.max(q.max,d)
 }
}
for(const k of ['width','height']){
 const d=Object.getOwnPropertyDescriptor(HTMLCanvasElement.prototype,k);if(!d?.get||!d?.set)throw Error('canvas descriptor unavailable '+k);
 Object.defineProperty(canvas,k,{configurable:true,enumerable:d.enumerable,get(){return d.get.call(this)},set(v){return qa0200Measure('resize'+k,d.set,[v],this)}});
}
for(const k of ['viewport','clear','drawElements','drawArrays','flush','uniformMatrix4fv','bufferData','bufferSubData','bindBuffer','texImage2D']){
 const original=gl[k];if(typeof original==='function')gl[k]=function(...args){return qa0200Measure(k,original,args,this)};
}
const qa0200Draw=drawScene,qa0200Render=render,qa0200Labels=labels,qa0200Guide=updateDirectionGuide;
drawScene=function(...a){return qa0200Measure('drawScene',qa0200Draw,a,this)};
labels=function(...a){return qa0200Measure('labels',qa0200Labels,a,this)};
updateDirectionGuide=function(...a){return qa0200Measure('guide',qa0200Guide,a,this)};
render=function(...a){
 if(!qa0200Run)return qa0200Render.apply(this,a);
 const f={started:performance.now(),angle:settings.elev,moving:v572Moving,scale:v572RenderScale(),priorWidth:canvas.width,priorHeight:canvas.height};
 qa0200Frame=f;let result;
 try{result=qa0200Render.apply(this,a);f.submitted=performance.now();if(qa0200Run.fence){gl.finish();f.completed=performance.now()}}
 finally{qa0200Frame=null;f.width=canvas.width;f.height=canvas.height;qa0200Run.frames.push(f)}
 return result;
};
window.__qaPhase={
 start(fence){qa0200Run={fence,start:performance.now(),frames:[]}},
 last(){return qa0200Run?.frames.at(-1)||null},
 count(){return qa0200Run?.frames.length||0},
 request(){request()},
 state(){return {scale:v572RenderScale(),high:v572Scale($('v572Quality').value,false,devicePixelRatio||1),moving:v572Moving}},
 stop(){const q=qa0200Run;qa0200Run=null;return q}
}
