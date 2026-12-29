// Research-only observer. Natural frame submission and explicit GPU fence are
// separate runs; gl.finish serializes GPU work and is NOT a real-device FPS test.
const v77PaintOrigRender=render;
let v77PaintRun=null;
render=function(...args){
 if(!v77PaintRun)return v77PaintOrigRender.apply(this,args);
 const row={started:performance.now(),angle:settings.elev,plane:settings.plane,moving:v572Moving,
   canvasWidth:canvas.width,canvasHeight:canvas.height};
 const result=v77PaintOrigRender.apply(this,args);
 row.submitted=performance.now();
 if(v77PaintRun.fence){gl.finish();row.completed=performance.now()}
 row.width=canvas.width;row.height=canvas.height;
 v77PaintRun.frames.push(row);return result;
};
window.__qaPaintCadence={
 start(fence){v77PaintRun={fence,start:performance.now(),frames:[]}},
 mark(label){return {label,time:performance.now()}},
 last(){return v77PaintRun?.frames.at(-1)||null},
 stop(){const q=v77PaintRun;v77PaintRun=null;return q}
};
