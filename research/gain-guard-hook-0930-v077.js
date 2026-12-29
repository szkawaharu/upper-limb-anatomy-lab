function qaCapBaseViewportStroke(d,dx,dy){
 const normal=.65*Math.min(canvas.clientWidth,canvas.clientHeight),mag=Math.hypot(dx,dy);
 if(!d?.origin||mag<1e-6)return {stroke:normal,min:120};
 const rect=canvas.getBoundingClientRect(),u=dx/mag,v=dy/mag;
 const bounds=[Math.max(0,rect.left),Math.max(0,rect.top),Math.min(innerWidth,rect.right),Math.min(innerHeight,rect.bottom)];
 const [x,y]=d.origin,limits=[];
 if(u>1e-6)limits.push((bounds[2]-x)/u);else if(u< -1e-6)limits.push((bounds[0]-x)/u);
 if(v>1e-6)limits.push((bounds[3]-y)/v);else if(v< -1e-6)limits.push((bounds[1]-y)/v);
 const floor=typeof v71DragEngine!=='undefined'&&v71DragEngine?.version==='0.77.0-short-edge'&&d?.anchorPose&&(d.anchorPose.elev<=10||d.anchorPose.elev>=170)?40:80;
 const available=Math.max(0,Math.min(...limits));
 // At elevation poles only, use the physically reachable edge stroke when
 // less than 42px remains. Keep at least 16px and original deadzone.
 if(floor===40&&available>=18&&available<42){const stroke=Math.min(normal,Math.max(16,available-2));return {stroke,min:Math.min(40,stroke)}}
 const stroke=Math.min(normal,Math.max(floor,available-12));
 return {stroke,min:Math.min(120,stroke)};
}
const qaCapEvents=[],qaCapLocks=[];
for(const k of ['pointerdown','pointermove','pointerup','pointercancel'])canvas.addEventListener(k,e=>qaCapEvents.push({event:k,trusted:e.isTrusted,type:e.pointerType,x:e.clientX,y:e.clientY,at:performance.now(),elev:settings.elev,requested:+$('elev').value,plane:+$('plane').value,field:directDrag?.field||null}),true);
const qaCapDrag0=v622Drag;
v622Drag=function(d,...args){const out=qaCapDrag0(d,...args),l=d.directionLock;if(l)qaCapLocks.push({at:performance.now(),side:d.side,mode:l.mode,angleDir:l.angleDir.slice(),screen:l.initialScreenDir.slice(),stroke:l.strokePixels,anchor:[l.originalElev,l.originalPlane],requested:[+$('elev').value,+$('plane').value]});return out};
window.__qaCap={
 setup(p,camera){
  setEdgeWorkspace(true);
  if(v56Side!==p.side)v56ChooseSide(p.side);
  for(const m of V60_ALL)$(m.id).checked=true;
  for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;
  $('cuffOnly').checked=false;$('v62Mode').value='common';$('v572Quality').value='auto';
  $('cameraAuto').checked=false;$('v572Fit').checked=false;$('v58Drag2D').checked=true;$('directJointChoice').value='auto';
  if(!grabMode)$('edgeQuickGrab').click();
  // Reset both arm poses without changing the original model, then set the active pose.
  const active=p.side;
  for(const side of [active==='right'?'left':'right',active]){
   if(v56Side!==side)v56ChooseSide(side);
   for(const [k,v]of Object.entries({elev:side===active?p.elev:0,plane:side===active?p.plane:0,axial:0,elbow:0,pronation:0,wristFlex:0,fingerCurl:0})){$(k).step='any';$(k).value=String(v)}update()
  }
  state.yaw=camera.yaw;state.pitch=camera.pitch;state.target=[...camera.target];state.zoom=camera.zoom;v572Moving=false;v572Pending=false;render();gl.finish();
  return this.meta()
 },
 meta(){const r=canvas.getBoundingClientRect();return {pose:v56ReadPose(),side:v56Side,requested:+$('elev').value,actual:settings.elev,moving:v572Moving,auto:$('cameraAuto').checked,protect:$('v572Fit').checked,camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom},rect:[r.left,r.top,r.width,r.height],visible:__labDeepMuscles().visible.length,glError:gl.getError()}},
 matrix(){
  const r=canvas.getBoundingClientRect(),left=Math.max(0,r.left),right=Math.min(innerWidth,r.right),top=Math.max(0,r.top),bottom=Math.min(innerHeight,r.bottom),cx=(left+right)/2,cy=(top+bottom)/2;
  const origins=[[cx,cy],[cx,top+30],[cx,top+52],[cx,top+92],[cx,bottom-30],[right-32,cy]];
  const dirs=[[0,-1],[0,1],[1,0],[-1,0],[.6,-.8],[-.6,-.8],[.6,.8]];
  const ranges={elev:[+$('elev').min,+$('elev').max],plane:[+$('plane').min,+$('plane').max],elbow:[+$('elbow').min,+$('elbow').max]},rows=[],fail=[];
  const engine=v71DragEngine,cur0=v622Pose(),equal=(a,b)=>a.elev===b.elev&&a.plane===b.plane;
  for(const side of ['left','right'])for(const elev of [0,5,47,90,165,180])for(const plane of [0,53,90])for(const origin of origins)for(const d of dirs){
   const anchor={...cur0,elev,plane},point=v622Point,project=v622Project,dx=d[0]*8,dy=d[1]*8,old=qaCapBaseViewportStroke({origin,anchorPose:anchor},dx,dy),cap=v73ViewportStroke({origin,anchorPose:anchor},dx,dy);
   function lock(g){return engine.lockDirection({anchor,side,field:'elev',dx,dy,point,project,ranges,strokePixels:g.stroke,minStrokePixels:g.min,gainLimited:g.gainLimited})}
   const lo=lock(old),lc0=lock({...cap,gainLimited:false}),lc=lock(cap);if(!lo||!lc){fail.push({reason:'missing',side,elev,plane,origin,d});continue}
   const solve=(l,t,current=anchor)=>engine.solve({lock:l,current,dx:d[0]*t,dy:d[1]*t,point,project,ranges});
   const key={side,elev,plane,origin,d,old:old.stroke,cap:cap.stroke,mode:lc.mode,primary:lc.angleDir,range:lc.lambdaRange};
   const checks={path:lo.mode===lc.mode&&JSON.stringify(lo.angleDir)===JSON.stringify(lc.angleDir)&&JSON.stringify(lo.lambdaRange)===JSON.stringify(lc.lambdaRange)&&equal(lo.anchor,lc.anchor),cap:Math.abs(cap.stroke-Math.min(old.stroke,160))<1e-6,dead:equal(solve(lc,0),anchor)&&equal(solve(lc,7),anchor),return:equal(solve(lc,0,solve(lc,80)),anchor),unchangedEdge:true,positiveMonotonic:true,negativeMonotonic:true,endpoint:true};
   const samples=[0,7,8,16,24,40,80,160],oldAngles=samples.map(t=>{const p=solve(lo,t);return [p.elev,p.plane]}),capAngles=samples.map(t=>{const p=solve(lc,t);return [p.elev,p.plane]});
   if(old.stroke<=160+1e-9)checks.unchangedEdge=JSON.stringify(oldAngles)===JSON.stringify(capAngles)&&JSON.stringify(lo.travelTable)===JSON.stringify(lc.travelTable);
   let maxStepOld=0,maxStepCap=0,maxPlaneOld=0,maxPlaneCap=0;
   function trace(l,sign){
    const table=l.travelTable[sign<0?0:1],end=table.at(-1)[1],endLam=table.at(-1)[0],dead=l.deadzonePixels,physicalEnd=l.mode==='pole-plane-lock'&&l.strokePixels<40?Math.max(end,dead+Math.min(5,end)):Math.max(end,dead+Math.min(12,end));
    let p=solve(l,0),prior=0,mono=true,maxStep=0,maxPlane=0,minT=0,maxT=0;
    for(let t=1;t<=Math.ceil(physicalEnd)+1;t++){const next=solve(l,sign*t,p),lambda=l.lambda;if(sign*lambda<sign*prior-1e-8)mono=false;prior=lambda;
     if(t>8)maxPlane=Math.max(maxPlane,Math.abs(next.plane-p.plane));maxStep=Math.max(maxStep,Math.abs(next.elev-p.elev));p=next;minT=Math.min(minT,next.elev);maxT=Math.max(maxT,next.elev)}
    // Assert original ray endpoint and no drift on return-to-start.
    return {mono,maxStep,maxPlane,end,endLam,physicalEnd,endpoint:Math.abs(l.lambda-endLam)<1e-8,final:[p.elev,p.plane],span:[minT,maxT]}
   }
   const op=trace(lo,1),on=trace(lo,-1),pp=trace(lc0,1),pn=trace(lc0,-1),cp=trace(lc,1),cn=trace(lc,-1);checks.positiveMonotonic=cp.mono;checks.negativeMonotonic=cn.mono;checks.endpoint=cp.endpoint&&cn.endpoint&&JSON.stringify(cp.final)===JSON.stringify(op.final)&&JSON.stringify(cn.final)===JSON.stringify(on.final);checks.previousCapEndpoint=JSON.stringify(cp.final)===JSON.stringify(pp.final)&&JSON.stringify(cn.final)===JSON.stringify(pn.final);checks.sameGainFlag=!!cap.gainLimited===(old.stroke>160+1e-9);
   maxStepOld=Math.max(op.maxStep,on.maxStep);maxStepCap=Math.max(cp.maxStep,cn.maxStep);maxPlaneOld=Math.max(op.maxPlane,on.maxPlane);maxPlaneCap=Math.max(cp.maxPlane,cn.maxPlane);checks.noElevWorse=maxStepCap<=Math.max(pp.maxStep,pn.maxStep);checks.noPlaneWorse=maxPlaneCap<=Math.max(pp.maxPlane,pn.maxPlane);
   // Same accumulated straight event endpoints with sparse versus dense positive samples.
   const slow=lock(cap),fast=lock(cap);let cur=anchor;
   for(const t of [8,16,24,40,60,80]){
    const args={lock:slow,anchor,current:cur,side,field:'elev',dx:d[0]*t,dy:d[1]*t,point,project,ranges,strokePixels:cap.stroke,finalize:t===80};
    const q=engine.refineDirection(args);if(q!==slow){Object.assign(slow,q)}cur=solve(slow,t,cur)
   }
   const fastEnd=solve(fast,80),slowEnd=cur;checks.sameDenseSparse=equal(fastEnd,slowEnd);
   const row={...key,checks,oldAngles,capAngles,maxStepOld,maxStepCap,maxPlaneOld,maxPlaneCap,previousCapMaxStep:Math.max(pp.maxStep,pn.maxStep),previousCapMaxPlane:Math.max(pp.maxPlane,pn.maxPlane),gainGuardMs:lc.gainGuardMs??0,gainGuardDecisions:lc.gainGuardDecisions??[],positiveEnd:cp,negativeEnd:cn};rows.push(row);
   if(Object.values(checks).some(x=>!x))fail.push(row)
  }
  return {rows,fail,rect:[left,top,right,bottom],count:rows.length,edgeUnchanged:rows.filter(x=>x.old<=160).length,capChanged:rows.filter(x=>x.old>160).length}
 },
 pick(dx,dy,side,edgeTarget=null){
  const r=canvas.getBoundingClientRect(),top=Math.max(0,r.top),bottom=Math.min(innerHeight,r.bottom),left=Math.max(0,r.left),right=Math.min(innerWidth,r.right),rows=[];
  const consider=(x,y,t)=>{const hit=v621Pick(x,y,false);if(x<left+10||x>right-10||y<top+10||y>bottom-10||x+dx<left+2||x+dx>right-2||y+dy<top+2||y+dy>bottom-2||hit?.field!=='elev'||hit.side!==side||document.elementFromPoint(x,y)!==canvas)return;
   const a=v622Pose(),g=v73ViewportStroke({origin:[x,y],anchorPose:a},dx,dy),old=qaCapBaseViewportStroke({origin:[x,y],anchorPose:a},dx,dy);
   const ranges={elev:[+$('elev').min,+$('elev').max],plane:[+$('plane').min,+$('plane').max],elbow:[+$('elbow').min,+$('elbow').max]},lock=v71DragEngine.lockDirection({anchor:a,side,field:'elev',dx,dy,point:v622Point,project:v622Project,ranges,strokePixels:g.stroke,minStrokePixels:g.min,gainLimited:g.gainLimited}),p=v71DragEngine.solve({lock,current:a,dx,dy,point:v622Point,project:v622Project,ranges});
   rows.push({x,y,t,hit,stroke:g.stroke,oldStroke:old.stroke,prediction:[p.elev,p.plane],initial:[a.elev,a.plane],mode:lock.mode});
  };
  if(edgeTarget!==null){for(let d=edgeTarget+4;d<=edgeTarget+36;d+=2){let y=dy<0?top+d:bottom-d;for(let x=left+12;x<right-12;x+=4)consider(x,y,.5)}}
  else for(const h of v621Handles().filter(h=>h.id==='elev'&&h.side===side))for(const t of [.5,.35,.65,.2,.8,.1,.9])consider(r.left+h.a[0]+t*(h.b[0]-h.a[0]),r.top+h.a[1]+t*(h.b[1]-h.a[1]),t);
  rows.sort((a,b)=>(edgeTarget===null?0:Math.abs(a.stroke-edgeTarget)-Math.abs(b.stroke-edgeTarget))||Math.abs(a.t-.5)-Math.abs(b.t-.5));
  return rows[0]||null
 },
 reset(){qaCapEvents.length=0;qaCapLocks.length=0},trace(){return {events:qaCapEvents.slice(),locks:qaCapLocks.slice()}},pressed(){return {field:directDrag?.field||null,side:directDrag?.side||null}}
};
