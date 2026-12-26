/* Research-only motion preview: select an already verified complete native
 * angle, NOT an interpolation of unqualified geometry or a final commit.
 * The UI must distinguish requested versus displayed elevation. */
(function(root,factory){
 const api=factory();if(typeof module==='object'&&module.exports)module.exports=api;else root.ExactAnchorPreview=api;
})(typeof globalThis!=='undefined'?globalThis:this,function(){
 function select(target,displayed,readyAngles,maxError=4.25,hysteresis=.75){
  if(!Number.isFinite(target)||!Number.isFinite(displayed)||!Array.isArray(readyAngles)||!Number.isFinite(maxError)||maxError<0||!Number.isFinite(hysteresis)||hysteresis<0)throw Error('invalid preview state');
  let best=null,bestError=Infinity;
  for(const e of readyAngles){
   if(!Number.isFinite(e))throw Error('invalid anchor');
   const error=Math.abs(e-target);
   if(error<bestError||(error===bestError&&Math.abs(e-displayed)<Math.abs(best-displayed))){best=e;bestError=error}
  }
  // Never show an out-of-window temporary pose, or redraw an unchanged pose.
  if(best===null||bestError>maxError||best===displayed||Math.abs(displayed-target)<=bestError+hysteresis)return null;
  return best;
 }
 function plan(anchors,needs,key,limit,reserve){
  if(!Array.isArray(anchors)||!Number.isSafeInteger(limit)||!Number.isSafeInteger(reserve)||limit<=0||reserve<0||reserve>=limit)throw Error('invalid memory budget');
  const unique=new Map();let bytes=0;
  for(const a of anchors){
   if(!Number.isFinite(a))throw Error('invalid anchor');
   for(const row of needs(a)){
    const shard=row[1],k=key(shard);
    if(!Number.isSafeInteger(shard.rawBytes)||shard.rawBytes<=0)throw Error('invalid anchor byte count');
    if(unique.has(k)){if(unique.get(k)[1].rawBytes!==shard.rawBytes)throw Error('conflicting anchor bytes');continue}
    unique.set(k,row);bytes+=shard.rawBytes;
   }
  }
  if(bytes+reserve>limit)throw Error('anchor plan exceeds verified cache reserve');
  return {unique,bytes,reserve,limit};
 }
 return {select,plan};
});
