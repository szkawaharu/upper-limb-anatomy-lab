/* Research-only reproducible replay. Simulated exact demand is filled instantly,
 * speculative latency is 1–3 request events; this is NOT actual browser latency.
 * Replaying prior real displayed-angle sequence is not actual request timing. */
const {planIntegerPrefetch}=require('../20261226-1900/integer_prefetch_planner.cjs');
const {planMotionPrefetch}=require('./motion_prefetch_planner.cjs');
const shards=Array.from({length:21},(_,i)=>({start:i*4,count:i===20?1:4,rawBytes:i===20?624228:2496912})),budgetBytes=50331648;
function sim(trace,planner,delay,warm,estimate){
 let cache=new Map(),pending=null,bytes=0,hits=0,misses=0,issued=0,hitPeak=0,dir=1;
 function insert(i){if(i<0)return;if(cache.has(i)){cache.delete(i);cache.set(i,true);return}const n=shards[i].rawBytes;while(bytes+n>budgetBytes&&cache.size){const j=cache.keys().next().value;cache.delete(j);bytes-=shards[j].rawBytes}cache.set(i,true);bytes+=n}
 const a0=Math.floor(trace[0]/4);insert(a0);for(const i of planIntegerPrefetch({shards,angle:trace[0],direction:1,present:[a0],budgetBytes,optionalLimit:warm}).order)insert(i);
 for(let k=0;k<trace.length;k++){
  const a=trace[k],i=Math.floor(a/4);if(pending&&pending.due<=k){insert(pending.i);pending=null}
  if(cache.has(i)){hits++;hitPeak=Math.max(hitPeak,a)}else misses++;
  insert(i);if(pending?.i===i)pending=null;if(k>0&&a!==trace[k-1])dir=Math.sign(a-trace[k-1]);
  const opt={shards,angle:a,direction:dir,present:[...cache.keys()],pending:pending?[pending.i]:[],budgetBytes,optionalLimit:2,moving:k>0&&a!==trace[k-1],history:trace.slice(Math.max(0,k-4),k+1),leadEvents:estimate};
  const v=planner(opt);if(v.order.some(j=>cache.has(j)||j===pending?.i||j===i||!v.window.includes(j))||v.bytes!==v.order.reduce((m,j)=>m+shards[j].rawBytes,0)||v.windowBytes>budgetBytes)throw Error('invalid schedule');
  if(!pending&&v.order.length){pending={i:v.order[0],due:k+delay};issued++}
 }
 return {hits,misses,issued,hitPeak};
}
function main(){
 let st=489173;const rnd=()=>{st=(Math.imul(st,1664525)+1013904223)>>>0;return st/2**32};
 // Exact displayed-angle sequence from earlier fully-warm WebKit receipt.
 const actual=[0,9,19,28,37,46,56,65,74,57,47,38,29,20,10,0],traces=[actual];
 for(let k=0;k<1200;k++){let a=Math.round(rnd()*80),d=rnd()<.5?1:-1,step=.5+rnd()*20,arr=[a];const n=8+Math.floor(rnd()*48);for(let i=1;i<n;i++){if(rnd()<.17)d=-d;if(rnd()<.12)step=.5+rnd()*22;step=Math.max(.25,Math.min(28,step+(rnd()-.5)*4));let b=Math.max(0,Math.min(80,Math.round(a+d*step)));if(b===a&&(a===0||a===80))d=-d;if(rnd()<.10)b=a;arr.push(b);a=b}traces.push(arr)}
 const sum=(r,x)=>{for(const k of Object.keys(r))r[k]+=x[k]},results=[];
 for(const warm of [0,8])for(const delay of [1,2,3]){
  const base={hits:0,misses:0,issued:0},one={...base},match={...base},under={...base},over={...base};
  for(const t of traces){sum(base,sim(t,planIntegerPrefetch,delay,warm,1));sum(one,sim(t,planMotionPrefetch,delay,warm,1));sum(match,sim(t,planMotionPrefetch,delay,warm,delay));sum(under,sim(t,planMotionPrefetch,delay,warm,Math.max(1,delay-1)));sum(over,sim(t,planMotionPrefetch,delay,warm,Math.min(3,delay+1)))}
  results.push({warm,delay,base,one,match,under,over,actual:{base:sim(actual,planIntegerPrefetch,delay,warm,1),one:sim(actual,planMotionPrefetch,delay,warm,1),match:sim(actual,planMotionPrefetch,delay,warm,delay)}});
 }
 return {scope:'Pure optimistic planner replay, no actual browser; one speculative block; estimated lead compared with known simulated delay and wrong estimates; 1200 synthetic traces and one recorded displayed-angle trace. Equal budget and cache policy, same demand, no geometry substitution.',traceCount:traces.length,budgetBytes,results};
}
module.exports={main};
if(require.main===module)console.log(JSON.stringify(main(),null,2));
