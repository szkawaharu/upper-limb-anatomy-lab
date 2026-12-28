/* Research: compare a synchronous already-resolved initial high seed to an
   interruptible staged initial high seed with a visible same-pose low preview.
   Actual trusted pointer input decides the final pose; no speculative frame. */
let qa0130Result=null,qa0130StartTime=0,qa0130InitialKind=null;
function qa0130Camera(){
 state.yaw=Math.PI;state.pitch=.075;state.target=[-.2676475950176378,.7069858546202128,-.26060073035764353];state.zoom=6.936414659371818;$('cameraAuto').checked=false;$('v572Fit').checked=false;v572ManualFraming=true;v572OrbitNeedsFit=false;
}
window.__qa0130={
 camera:qa0130Camera,
 async low(){qa0130Camera();__qa91.mode('cache');__qa91.moving(true);const c=await __qa83.capture();__qa91.moving(false);return c},
 start(kind){
  qa0130Result=null;qa0130InitialKind=kind;qa0130StartTime=performance.now();
  setTimeout(async ()=>{
   const start=performance.now(),initialKey=qa2130HighKey();
   try{
    if(kind==='sync'){const f=__qa0000Seed.frameCamera();const proof=await __qa0000Seed.initialProof();qa0130Result={kind,started:start,ended:performance.now(),frame:f,proof,presented:true,aborted:false};}
    else if(kind==='staged'){
     const f=await qaFineRun({pauseMs:0});let seeded=false;
     if(f.presented&&!f.aborted&&qa0100Eligible()&&initialKey===qa2130HighKey())seeded=qa0100Detach(qa2030Target,initialKey);
     delete f.png;qa0130Result={kind,started:start,ended:performance.now(),frame:f,presented:!!f.presented,aborted:!!f.aborted,seeded};
    }else throw Error('bad initial mode');
   }catch(e){qa0130Result={kind,error:String(e),ended:performance.now()}}
  },0);
  return {kind,scheduled:qa0130StartTime,pose:v56ReadPose(),camera:{yaw:state.yaw,pitch:state.pitch,target:[...state.target],zoom:state.zoom}}
 },
 status(){return {kind:qa0130InitialKind,start:qa0130StartTime,result:qa0130Result,seed:__qa0000Seed.status(),native:__qa2230.status(),fine:__qaFine.status(),progressive:__qa1900.state()}}
};