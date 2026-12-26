const {planIntegerPrefetch}=require('../20261226-1900/integer_prefetch_planner.cjs');
/* Research-only forecast of integer chart blocks using only prior requested
 * angles. Does not render, admit, interpolate, fetch or cancel any frame.
 * Caller retains exact demand priority and a single speculative job.
 * The existing bounded planner controls the window and idle behavior. */
function planMotionPrefetch(options){
 const history=options.history??[],leadEvents=options.leadEvents??1,base=planIntegerPrefetch(options);
 if(!Number.isInteger(leadEvents)||leadEvents<1||leadEvents>3)throw Error('invalid lead estimate');
 if(!Array.isArray(history)||history.some(x=>!Number.isFinite(x)))throw Error('invalid request history');
 if(!options.moving||base.active===null||!base.window.length||history.length<2)return base;
 if(history.at(-1)!==options.angle)throw Error('stale motion history');
 const dir=options.direction??1,cap=Math.min(2,options.optionalLimit??8);
 if(cap===0)return base;
 const deltas=[];
 for(let i=history.length-1;i>=1&&deltas.length<3;i--){
  const v=history[i]-history[i-1];if(v===0)continue;
  if(Math.sign(v)!==dir)break;
  deltas.push(Math.abs(v));
 }
 if(!deltas.length)return base;
 const sorted=[...deltas].sort((a,b)=>a-b);
 const stride=sorted[Math.floor((sorted.length-1)/2)];
 if(!Number.isFinite(stride)||stride<=0)return base;
 const shards=options.shards,window=new Set(base.window),have=new Set([...(options.present??[]),...(options.pending??[]),base.active]),order=[];
 const add=i=>{if(i>=0&&window.has(i)&&!have.has(i)&&order.length<cap){order.push(i);have.add(i);}};
 const lo=shards[base.window[0]].start,hi=shards[base.window.at(-1)].start+shards[base.window.at(-1)].count-1;
 for(const step of [leadEvents,leadEvents+1]){const a=Math.max(lo,Math.min(hi,options.angle+dir*stride*step));add(shards.findIndex(s=>s.start<=a&&a<s.start+s.count));}
 for(const i of base.order)add(i);
 return {...base,order,bytes:order.reduce((n,i)=>n+shards[i].rawBytes,0),forecastStride:stride,leadEvents};
}
if(typeof module==='object')module.exports={planMotionPrefetch};
