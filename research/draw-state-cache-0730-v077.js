// Research-only exact uniform/state submission deduplication, scoped to one scene.
// No geometry, shaders, draw order, dimensions, quality, viewport or GL completion changes.
// Strict identical arguments only; state starts unknown each scene. Original methods restored.
const qa73OriginalScene=drawScene;
const qa73Methods=['uniform1f','uniform2fv','uniform3fv','uniform4fv','uniformMatrix4fv','enable','disable','depthMask','enableVertexAttribArray','disableVertexAttribArray','useProgram'];
const qa73Native=Object.fromEntries(qa73Methods.map(n=>[n,gl[n]]));
let qa73Mode='off',qa73Rows=[],qa73Last=null;
function qa73Scene(){
 if(SOFTWARE||qa73Mode==='off')return qa73OriginalScene();
 const start=performance.now(),row={mode:qa73Mode,angle:settings.elev,moving:v572Moving,requested:{},submitted:{},skipped:{}};
 const un=new Map(),caps=new Map(),attrs=new Map();let mask,program0,programKnown=false;
 const same=(a,b)=>a!==undefined&&Object.is(a,b);
 // cache the exact original values, not approximate or quantized values
 const equal=(a,b)=>{if(!a||a.length!==b.length)return false;for(let i=0;i<a.length;i++)if(!Object.is(a[i],b[i]))return false;return true};
 for(const name of qa73Methods){
  row.requested[name]=row.submitted[name]=row.skipped[name]=0;
  gl[name]=function(...args){
   row.requested[name]++;let dup=false;
   const a=args[0],b=args[1],cache=qa73Mode==='cache';
   if(name==='useProgram'){
    // Program switch invalidates uniform state and vertex attribute dedup conservatively.
    if(!programKnown||a!==program0){un.clear();attrs.clear();program0=a;programKnown=true}
    // Always execute useProgram: no assumptions about program validity or side effects.
   }else if(name==='uniform1f'&&a!==null&&a!==undefined&&Number.isFinite(b)){
    const p=un.get(a);dup=p?.name===name&&Object.is(p.value,b);un.set(a,{name,value:b});
   }else if(name.startsWith('uniform')&&a!==null&&a!==undefined){
    const isMat=name==='uniformMatrix4fv';const v=isMat?args[2]:b;
    if(v&&typeof v.length==='number'&&(!isMat||b===false)&&Array.from(v).every(Number.isFinite)){
     const p=un.get(a);dup=p?.name===name&&equal(p.value,v);
     if(!dup)un.set(a,{name,value:Array.from(v)});
    }else un.delete(a);
   }else if(name==='enable'||name==='disable'){const v=name==='enable';dup=caps.get(a)===v&&caps.has(a);caps.set(a,v)}
   else if(name==='depthMask'){dup=mask!==undefined&&Object.is(mask,a);mask=a}
   // Vertex attrib dedup deliberately excluded: extension VAO state may be external.
   if(cache&&dup){row.skipped[name]++;return}
   row.submitted[name]++;return qa73Native[name].apply(gl,args);
  }
 }
 try{return qa73OriginalScene()}finally{
  for(const name of qa73Methods)gl[name]=qa73Native[name];
  row.jsMs=performance.now()-start;qa73Last=row;qa73Rows.push(row);if(qa73Rows.length>500)qa73Rows.shift();
 }
}
drawScene=qa73Scene;
window.__qa73draw={
 mode(m){if(!['off','count','cache'].includes(m))throw Error('mode');qa73Mode=m;qa73Rows=[];qa73Last=null},
 config(e,yaw=225,neck=0,scap='opaque',both=true,rib=true){
  $('v56Back').checked=true;for(const m of V60_ALL)$(m.id).checked=true;
  __qa63.pose(e);state.yaw=yaw*Math.PI/180;$('neckRotation').value=String(neck);$('scapulaDisplay').value=scap;$('v56Both').checked=both;
  $('rib').checked=rib;update();request();
 },
 async capture(){
  const start=performance.now();render();const js=performance.now()-start;gl.finish();const finish=performance.now()-start;
  const raw=new Uint8Array(canvas.width*canvas.height*4);gl.readPixels(0,0,canvas.width,canvas.height,gl.RGBA,gl.UNSIGNED_BYTE,raw);
  const err=gl.getError(),row=qa73Last;return {js,finish,err,sha:await qa63Hash(raw),w:canvas.width,h:canvas.height,angle:settings.elev,plane:settings.plane,neck:v73NeckAngleValue(),both:$('v56Both').checked,rib:settings.rib,scapula:settings.scapulaDisplay,visible:V60_ALL.filter(s=>v58Visible(s)&&v58Meshes.has(s.id)).map(s=>s.id),torso:v57VisibleTorso().length,row,png:canvas.toDataURL('image/png')};
 },
 records(){return qa73Rows.slice()},status(){return {software:SOFTWARE,webgl2:typeof gl.getBufferSubData==='function',attributes:gl.getContextAttributes(),pose:settings.elev,requested:Number($('elev').value),moving:v572Moving,auto:$('cameraAuto').checked,ref:$('normalLevatorEnable').checked};},
};
