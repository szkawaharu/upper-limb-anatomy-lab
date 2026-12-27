/** Research-only exact-cache prewarm planning. A candidate is a possible
 * frame whose complete bracket metadata was validated by the caller, not a
 * verified decoded frame. This module never decodes, renders, moves bones,
 * approves a pose or alters the latest request. Only the existing checked
 * exact-pose gate may display a ready frame. */
function planSpreadPrewarm({sceneKey,lo,hi,currentAngle,candidates,requiredCharts,pinned=[],budgetBytes,reserveBytes=0,maxPoses=Infinity,nearRadius=0,localBudgetBytes=0}) {
 const n=Number.isFinite, validAngle=x=>n(x)&&x>=0&&x<=180, validBytes=x=>Number.isSafeInteger(x)&&x>0;
 if(typeof sceneKey!=="string"||!sceneKey||!validAngle(lo)||!validAngle(hi)||lo>hi||!validAngle(currentAngle)||currentAngle<lo||currentAngle>hi||
   !validBytes(budgetBytes)||!Number.isSafeInteger(reserveBytes)||reserveBytes<0||reserveBytes>budgetBytes||!Array.isArray(candidates)||!Array.isArray(pinned)||
   !Array.isArray(requiredCharts)||!requiredCharts.length||requiredCharts.some(x=>typeof x!=="string"||!x)||new Set(requiredCharts).size!==requiredCharts.length||
   !(maxPoses===Infinity||Number.isSafeInteger(maxPoses)&&maxPoses>=0)||!n(nearRadius)||nearRadius<0||nearRadius>180||!Number.isSafeInteger(localBudgetBytes)||localBudgetBytes<0||localBudgetBytes>budgetBytes)throw Error("invalid plan configuration");
 const registry=new Map(),selectedKeys=new Set(),approved=[],angleSet=new Set([currentAngle]),available=[];
 function part(p){if(!p||typeof p.key!=="string"||!p.key||!validBytes(p.rawBytes))throw Error("invalid shard metadata");const prev=registry.get(p.key);if(prev!==undefined&&prev!==p.rawBytes)throw Error("conflicting shard size");registry.set(p.key,p.rawBytes);return p.key}
 for(const p of pinned)selectedKeys.add(part(p));
 const bytes=keys=>{let sum=0;for(const k of keys){sum+=registry.get(k);if(!Number.isSafeInteger(sum))throw Error("shard budget overflow")}return sum};
 const pinnedBytes=bytes(selectedKeys),cap=budgetBytes-reserveBytes;
 if(pinnedBytes>cap)return {status:"blocked",reason:"pinned + reserved budget",sceneKey,selectedAngles:[],loadKeys:[],plannedBytes:pinnedBytes,reserveBytes,cacheBudget:budgetBytes};
 const seenAngles=new Set();
 for(const c of candidates){
   if(!c||c.sceneKey!==sceneKey||c.manifestVerified!==true||c.completeBracket!==true)continue;
   if(!validAngle(c.angle)||c.angle<lo||c.angle>hi||!Array.isArray(c.parts)||!c.parts.length)continue;
   const chartIds=new Set(c.parts.map(p=>p?.chartId));if(requiredCharts.some(k=>!chartIds.has(k))||[...chartIds].some(k=>!requiredCharts.includes(k)))continue;
   if(seenAngles.has(c.angle))throw Error("duplicate exact angle candidate");seenAngles.add(c.angle);
   const keys=[...new Set(c.parts.map(part))];available.push({angle:c.angle,keys});
 }
 // The current displayed angle is known separately; if it has a declared
 // complete bracket, its shards must remain pinned throughout the plan.
 // Reject instead of assuming the frame is safe to evict.
 const cur=available.find(x=>x.angle===currentAngle);
 if(cur&&cur.keys.some(k=>!selectedKeys.has(k)))return {status:"blocked",reason:"current decoded bracket not pinned",sceneKey,selectedAngles:[],loadKeys:[],plannedBytes:pinnedBytes,reserveBytes,cacheBudget:budgetBytes};
 const score=angles=>{
   const a=[...new Set([lo,hi,...angles])].sort((a,b)=>a-b);let worst=0,squares=0;
   for(let i=1;i<a.length;i++){const d=a[i]-a[i-1];worst=Math.max(worst,d);squares+=d*d}
   return {worst,squares};
 };
 const initial=score(angleSet);let currentBytes=pinnedBytes,localAddedBytes=0;
 const admit=(p,newKeys,cost)=>{for(const k of newKeys)selectedKeys.add(k);currentBytes+=cost;angleSet.add(p.angle);approved.push({angle:p.angle,requiredKeys:p.keys,incrementalBytes:cost})};
 // Optional small, symmetric local reserve for short reversals. Never
 // consume the separate latest-target reserve or exceed global budget.
 const localCandidates=available.filter(p=>Math.abs(p.angle-currentAngle)<=nearRadius&&!angleSet.has(p.angle)).sort((a,b)=>Math.abs(a.angle-currentAngle)-Math.abs(b.angle-currentAngle)||a.angle-b.angle);
 for(const p of localCandidates){if(approved.length>=maxPoses)break;const keys=p.keys.filter(k=>!selectedKeys.has(k)),cost=bytes(keys);if(cost>localBudgetBytes-localAddedBytes||cost>cap-currentBytes)continue;admit(p,keys,cost);localAddedBytes+=cost;}

 while(approved.length<maxPoses){
  const prior=score(angleSet);let best=null;
  for(const p of available){if(angleSet.has(p.angle))continue;const newKeys=p.keys.filter(k=>!selectedKeys.has(k)),cost=bytes(newKeys);if(cost>cap-currentBytes)continue;
   const next=score([...angleSet,p.angle]),benefit=prior.squares-next.squares;
   // Zero-increment frames can be requested from the same planned shards.
   // Endpoints do not improve virtual gap score but are useful exact poses;
   // defer them behind gap reductions unless already free.
   const rank=cost===0?Infinity:benefit/cost;
   const cand={p,newKeys,cost,next,benefit,rank};
   if(!best||rank>best.rank||rank===best.rank&&(next.worst<best.next.worst||next.worst===best.next.worst&&(benefit>best.benefit||benefit===best.benefit&&p.angle<best.p.angle)))best=cand;
  }
  if(!best)break;
  admit(best.p,best.newKeys,best.cost);
 }
 const final=score(angleSet),pinnedSet=new Set(pinned.map(x=>x.key));
 return {status:"planned",sceneKey,selectedAngles:approved.map(x=>x.angle),poses:approved,
  loadKeys:[...selectedKeys].filter(k=>!pinnedSet.has(k)),pinnedKeys:[...pinnedSet],plannedBytes:currentBytes,
  reserveBytes,cacheBudget:budgetBytes,localAddedBytes,nearRadius,localBudgetBytes,initialVirtualGap:initial.worst,finalVirtualGap:final.worst,initialGapSquareSum:initial.squares,finalGapSquareSum:final.squares,
  notDecodedOrDisplayVerified:true};
}
export {planSpreadPrewarm};