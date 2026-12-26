/* Research-only exact integer-chart prefetch order. This plans requests, never
 * changes displayed angles or substitutes geometry. A caller still owns the
 * shared bounded LRU and demand/abort rules. Output excludes present blocks.
 * At idle: first two direct neighbors, then spread coverage. During motion:
 * next two blocks in travel direction only, never broad speculative burst. */
function planIntegerPrefetch({shards,angle,direction=1,present=[],pending=[],budgetBytes,optionalLimit=8,moving=false}){
 if(!Array.isArray(shards)||!shards.length||!Number.isFinite(angle)||!Number.isSafeInteger(budgetBytes)||budgetBytes<0||!Number.isSafeInteger(optionalLimit)||optionalLimit<0)throw Error('invalid prefetch plan');
 if(direction!==1&&direction!==-1)throw Error('invalid direction');
 let cursor=shards[0].start;
 for(const s of shards){if(!Number.isSafeInteger(s.start)||!Number.isSafeInteger(s.count)||s.count<1||s.start!==cursor||!Number.isSafeInteger(s.rawBytes)||s.rawBytes<1)throw Error('invalid shard layout');cursor+=s.count;}
 const active=shards.findIndex(s=>s.start<=angle&&angle<s.start+s.count);
 if(active<0)return {active:null,window:[],order:[],bytes:0};
 const have=new Set([...present,...pending]);for(const i of have)if(!Number.isSafeInteger(i)||i<0||i>=shards.length)throw Error('invalid existing block');
 if(shards[active].rawBytes>budgetBytes)return {active,window:[],order:[],bytes:0};
 let lo=active,hi=active,sum=shards[active].rawBytes;
 // This is a total window budget, not an incremental allocation. Expand
 // forward in travel direction first and then backwards if it fits.
 for(const dir of [direction,-direction])while(true){const i=dir>0?hi+1:lo-1;if(i<0||i>=shards.length||sum+shards[i].rawBytes>budgetBytes)break;sum+=shards[i].rawBytes;if(dir>0)hi=i;else lo=i}
 const window=Array.from({length:hi-lo+1},(_,i)=>i+lo);
 const occupied=new Set([...have].filter(i=>lo<=i&&i<=hi));occupied.add(active);
 const order=[];let bytes=0;
 function add(i){if(i<lo||i>hi||occupied.has(i)||order.length>=optionalLimit)return false;order.push(i);occupied.add(i);bytes+=shards[i].rawBytes;return true}
 for(const k of [1,2])add(active+direction*k);
 if(moving)return {active,window,order,bytes,windowBytes:sum};
 // Prioritize coverage of currently uncovered portions of the exact chart,
 // avoiding dense local prefetch that never reaches the upper range.
 while(order.length<optionalLimit){let best=null,score=-1;
  for(const i of window){if(occupied.has(i))continue;let d=Infinity;for(const j of occupied)d=Math.min(d,Math.abs(i-j));
   if(d>score||(d===score&&best!==null&&(Math.abs(i-active)<Math.abs(best-active)||(Math.abs(i-active)===Math.abs(best-active)&&direction*(i-best)>0)))){best=i;score=d}
  }if(best===null)break;add(best);
 }
 return {active,window,order,bytes,windowBytes:sum};
}
if(typeof module==='object')module.exports={planIntegerPrefetch};