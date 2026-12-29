const v77TraceRender=render;let v77QualityTrace=null;
render=function(...args){
 if(!v77QualityTrace)return v77TraceRender.apply(this,args);
 const f={started:performance.now(),angle:settings.elev,plane:settings.plane,moving:v572Moving,mode:$('v572Quality').value,scale:v572RenderScale()};
 const result=v77TraceRender.apply(this,args);f.submitted=performance.now();if(v77QualityTrace.fence){gl.finish();f.completed=performance.now()}
 f.width=canvas.width;f.height=canvas.height;v77QualityTrace.frames.push(f);return result;
};
for(const kind of ['pointerdown','pointerup','pointercancel'])canvas.addEventListener(kind,e=>{if(v77QualityTrace&&e.isTrusted)v77QualityTrace.events.push({kind,time:performance.now(),angle:settings.elev,type:e.pointerType})},true);
window.__qaQualityHandoff={
 start(fence){v77QualityTrace={fence,start:performance.now(),frames:[],events:[]}},
 last(){return v77QualityTrace?.frames.at(-1)||null},
 state(){const mode=$('v572Quality').value;return {mode,scale:v572RenderScale(),high:v572Scale(mode,false,devicePixelRatio||1),moving:v572Moving,width:canvas.width,height:canvas.height}},
 setMode(mode){$('v572Quality').value=mode;$('v572Quality').dispatchEvent(new Event('change'));return this.state()},
 stop(){const q=v77QualityTrace;v77QualityTrace=null;return q}
};
