// Research-only atomic frame coordinator for a proven geometry package.
// A cache miss holds the last complete skeleton+muscle frame: never combine
// a stale muscle with new bones during asynchronous geometry loading.
// The caller must pass the exact calibrated query and whole renderer state.
// No automatic activation or publication in the normal app.
export function createVerifiedPoseFrameCoordinator({provider,commit,onBusy=()=>{},onError=()=>{}}={}){
 if(!provider||typeof provider.supportsPose!=='function'||typeof provider.peekPose!=='function'||typeof provider.loadPose!=='function'||typeof commit!=='function')throw Error('missing frame coordinator dependency');
 let serial=0,queued=null,pumpRunning=false,busy=false,disposed=false;
 const busySet=v=>{if(busy!==v){busy=v;onBusy(v)}};
 const current=f=>!disposed&&f.id===serial;
 function publish(f,geometry,mode){
  if(!current(f))return false;
  // This is the sole commit point; skeletonState and verified mesh are paired.
  commit(Object.freeze({id:f.id,query:f.query,skeletonState:f.skeletonState,geometry,mode,researchOnly:true}));
  return current(f);
 }
 function failure(f,err){if(current(f)){busySet(false);onError(err,f.id)}}
 async function pump(){
  if(pumpRunning||disposed)return;
  pumpRunning=true;
  try{
   while(queued&&!disposed){
    const f=queued;queued=null;
    if(!current(f))continue;
    try{
     const hit=provider.peekPose(f.query);
     const g=hit??await provider.loadPose(f.query);
     if(!current(f))continue;
     if(!g)throw Error('supported pose did not return verified geometry');
     if(publish(f,g,'verified'))busySet(false);
    }catch(err){failure(f,err)}
   }
  }finally{pumpRunning=false;if(queued&&!disposed)void pump();}
 }
 function request({query,skeletonState}={}){
  if(disposed)throw Error('coordinator disposed');
  // Prevent callers mutating a queued query/pose while bytes arrive.
  // Reject noncloneable snapshots. No reading arbitrary DOM state here.
  const snapshot={query:structuredClone(query),skeletonState:structuredClone(skeletonState)};
  const f={id:++serial,...snapshot};
  queued=null;
  try{
   if(!provider.supportsPose(f.query)){
    if(publish(f,null,'ordinary-unsupported'))busySet(false);
    return Object.freeze({id:f.id,status:'ordinary-unsupported'});
   }
   const cached=provider.peekPose(f.query);
   if(cached){if(publish(f,cached,'verified'))busySet(false);return Object.freeze({id:f.id,status:'committed'});}
   // Don't commit skeletonState alone. Coalesce to newest requested full frame.
   queued=f;busySet(true);void pump();
   return Object.freeze({id:f.id,status:'waiting-for-verified-geometry'});
  }catch(err){failure(f,err);return Object.freeze({id:f.id,status:'failed'});}
 }
 return Object.freeze({request,dispose(){disposed=true;queued=null;++serial;busySet(false)},state:()=>Object.freeze({serial,busy,pumpRunning,queued:queued!==null,disposed,researchOnly:true})});
}
