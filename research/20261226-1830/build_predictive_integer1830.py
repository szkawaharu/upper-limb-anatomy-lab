"""P90 0–80 exact integer block demand+bounded idle-priority prefetch. Fractional brackets unchanged, shared LRU48MiB; one speculative job only, same pending map as demand, no full eager allocation. Research-only diagnostic."""
from pec_chart2030 import *
from research.native_free_frame import _pack,_unzigzag
import gzip,copy
O=P('recovery1226-1830/work');T=P('recovery1226-1730/work/next80');D=P('user-review-1222/2300/v7-code-fixture/dist');M=D/'ac-1830-p90-codec-new/manifest.json';B=D/'diagnostic-1830-codec-sync.html';C=D/'ac-1830-p90-predictive';C.mkdir(exist_ok=True);m=J(M);v=m['charts']['trap'];c=PecChart(T/'1730-p90-trap-0-80-final-joined.npz');HB=lambda b:hashlib.sha256(b).hexdigest();assert H(c.path)==v['sourceSHA']
ids=np.flatnonzero(np.repeat(c.C==0,3));ix=np.flatnonzero(c.A==np.rint(c.A));assert np.array_equal(c.A[ix],np.arange(81))and len(ids)==v['freeStride'];raw=np.ascontiguousarray(c.Q.reshape(len(c.A),-1).view('<u4')[ix][:,ids])
shards=[];first=0
for j in range(first,len(raw),4):
 u=np.ascontiguousarray(raw[j:j+4]);opts=[(e,_pack(u,e))for e in ['xor-shuffle-gzip','delta-spatial-shuffle-gzip']];enc,buf=min(opts,key=lambda x:len(x[1]));f=C/(HB(buf)+'.gz');f.write_bytes(buf);r=np.frombuffer(gzip.decompress(buf),'u1').reshape(4,-1).T.copy().view('<u4').reshape(len(u),len(ids))
 if enc=='xor-shuffle-gzip':
  for i in range(1,len(u)):r[i]^=r[i-1]
 else:
  q=r[0].reshape(-1,3);q[1:]=_unzigzag(q[1:]);np.cumsum(q,axis=0,dtype='<u4',out=q);r[1:]=_unzigzag(r[1:]);np.cumsum(r,axis=0,dtype='<u4',out=r)
 assert np.array_equal(r,u);shards.append(dict(file='./'+C.name+'/'+f.name,sha=HB(buf),bytes=len(buf),rawBytes=u.nbytes,rawSHA=HB(u.tobytes()),start=j,count=len(u),encoding=enc))
v['integer1500']=dict(first=0,last=80,stride=len(ids),count=81,bytes=raw.nbytes,sha=HB(raw.tobytes()),shards=shards,packedBytes=sum(q['bytes']for q in shards));mp=C/'manifest.json';mp.write_text(json.dumps(m,indent=2));s0=B.read_text().replace('./ac-1830-p90-codec-new/manifest.json','./'+C.name+'/manifest.json').replace(H(M),H(mp))
patches=[
("dy1530={m,charts};","""for(const d of Object.values(charts)){if(d.m.integer1500){const q=d.m.integer1500;if(q.stride!==d.m.freeStride||q.count!==q.last-q.first+1||q.bytes!==q.count*q.stride*4)throw Error('integer descriptor');NativeShardCache1030.validateLayout(q.shards,q.count,q.stride);const freeIndex=new Int32Array(d.C.length);freeIndex.fill(-1);let j=0;for(let i=0;i<d.C.length;i++)if(!d.C[i])freeIndex[i]=j++;if(j*3!==q.stride)throw Error('integer selection');d.integer={desc:q,freeIndex};}}
 dy1530={m,charts};"""),
("function integer2030Frame(d,e){const x=d?.integer;if(!x||!Number.isInteger(e)||e<x.desc.first||e>x.desc.last)return null;return x.frames.subarray((e-x.desc.first)*x.desc.stride,(e-x.desc.first+1)*x.desc.stride)}","""let predictive1500Enabled=false,predictive1500Dir=1,predictive1500Timer=null,predictive1500Failed=new Set(),predictive1500Stats={started:0,completed:0,discarded:0,cancelled:0,failed:0};
function integerDemand1500Shard(d,e){const x=d?.integer;if(!x||!Number.isInteger(e)||e<x.desc.first||e>x.desc.last)return null;const j=e-x.desc.first;return x.desc.shards.find(q=>q.start<=j&&j<q.start+q.count)||null}
function integer2030Frame(d,e){const sh=integerDemand1500Shard(d,e);if(!sh)return null;const v=lazy1030Cache.get(lazy1030Key(sh));if(!v)return null;const j=e-d.integer.desc.first-sh.start,n=d.m.freeStride;return v.subarray(j*n,(j+1)*n)}"""),
("for(let k=0;k<3;k++)U[j+k]=ixFrame[ii+k];}","for(let k=0;k<3;k++)U[j+k]=ixFrame[ii+k];freeJ+=3;}"),
("for(const k of names){const d=dy1530.charts[k];if(!d?.m.lazyExact)","for(const k of names){const d=dy1530.charts[k],intShard=k==='trap'?integerDemand1500Shard(d,e):null;if(intShard){out.set(lazy1030Key(intShard),[d,intShard]);continue}if(!d?.m.lazyExact)"),
("lazy1030BaseCommit();lazy1030Pin(gate1530Target());","lazy1030BaseCommit();lazy1030Pin(gate1530Target());predictive1500Kick();"),
("if(!lazy1030Cache.pins.has(key)&&!job.cancelling){job.cancelling=true;","if(!lazy1030Cache.pins.has(key)&&!job.cancelling&&!(job.prefetch&&lazy1030Ready(t)&&predictive1500Candidates(t).some(([d,s])=>lazy1030Key(s)===key))){job.cancelling=true;"),
("g.requests++;g.requested=t.e;g.error=null;cancel1200Obsolete(t);","g.requests++;if(g.requested!==null&&t.e!==g.requested)predictive1500Dir=Math.sign(t.e-g.requested);g.requested=t.e;g.error=null;cancel1200Obsolete(t);"),
("dy1530?.charts.trap.integer?.frames.byteLength??0","0")
]
for a,b in patches:assert s0.count(a)==1,a;s0=s0.replace(a,b)
a="window.__lazy1030={status()"
b="""// Speculative exact integer block scheduling uses the SAME pending job map,
// decoded cache, and current/wanted pins as demand. At most one speculative
// fetch, never displacing requested brackets. Cancellation on changed input.
function predictive1500Candidates(t){
 if(!predictive1500Enabled||!t.valid||lazy1030WantedMode!=='candidate'||!dy1530)return [];
 const d=dy1530.charts.trap,x=d.integer;if(!x)return [];const j=Math.max(0,Math.min(x.desc.count-1,Math.floor(t.e-x.desc.first))),sh=x.desc.shards.find(q=>q.start<=j&&j<q.start+q.count);if(!sh)return[];
 const i=x.desc.shards.indexOf(sh),order=predictive1500Dir>=0?[i,i+1,i+2,i+3,i-1]:[i,i-1,i-2,i-3,i+1];return order.filter(k=>k>=0&&k<x.desc.shards.length).map(k=>[d,x.desc.shards[k]]);
}
function predictive1500Kick(){
 if(!predictive1500Enabled||predictive1500Timer!==null)return;
 predictive1500Timer=setTimeout(()=>{predictive1500Timer=null;predictive1500Pump()},35);
}
function predictive1500Pump(){
 const g=gate1530,t=gate1530Target();if(g.wanted!==null||g.error||latest1130Active.size)return;
 const next=predictive1500Candidates(t).find(([d,s])=>!lazy1030Cache.has(lazy1030Key(s))&&!latest1130Active.has(lazy1030Key(s))&&!predictive1500Failed.has(lazy1030Key(s)));if(!next)return;
 const [d,s]=next,key=lazy1030Key(s);if(s.rawBytes>latest1130Limit)return;const promise=fast2030Decode(s,d.m.freeStride||d.X.length);latest1130Active.set(key,{raw:s.rawBytes,angle:t.e,promise,cancelling:false,prefetch:true});predictive1500Stats.started++;latest1130Status();
 promise.then(v=>{const now=gate1530Target();latest1130Wanted(now);if(lazy1030Cache.pins.has(key)||predictive1500Candidates(now).some(([d,s])=>lazy1030Key(s)===key)){lazy1030Cache.insert(key,v,s.rawBytes);predictive1500Stats.completed++;}else predictive1500Stats.discarded++;
 if(g.wanted!==null&&!g.error&&lazy1030Ready(now))gate1530Commit();
 }).catch(err=>{if(err.name==='AbortError'){predictive1500Stats.cancelled++;return}predictive1500Stats.failed++;predictive1500Failed.add(key);if(g.wanted!==null&&latest1130Wanted(gate1530Target()).some(([d,s])=>lazy1030Key(s)===key)){g.error=String(err);$('elevV').textContent=String(settings.elev)+'°（読み込み失敗）';}});
 promise.finally(()=>{}).catch(()=>{});
 // attach finalization to handled promise without any unhandled rejection
 promise.then(()=>{},()=>{}).finally(()=>{latest1130Active.delete(key);latest1130Status();if(g.wanted!==null&&!g.error)gate1530Pump();else predictive1500Kick()});
}
window.__predictive1500={enable(v){predictive1500Enabled=!!v;predictive1500Failed.clear();predictive1500Dir=1;if(v)predictive1500Kick();else for(const [k,j]of latest1130Active)if(j.prefetch&&!lazy1030Cache.pins.has(k)&&!j.cancelling){j.cancelling=true;j.promise.cancel()}},status(){return {enabled:predictive1500Enabled,stats:{...predictive1500Stats},cache:lazy1030Cache.status(),inflight:latest1130Bytes()}},clearUnpinned(){if(gate1530.wanted!==null||latest1130Active.size)throw Error('busy');for(const [k,v]of lazy1030Cache.entries)if(!lazy1030Cache.pins.has(k)){lazy1030Cache.entries.delete(k);lazy1030Cache.bytes-=v.byteLength}return lazy1030Cache.status()}};
window.__lazy1030={status()"""
assert s0.count(a)==1;s0=s0.replace(a,b)
# Ensure prefetch finalizer runs only after cache insert callback, not competing
s0=s0.replace("promise.then(v=>{const now=gate1530Target();latest1130Wanted(now);","const handled=promise.then(v=>{const now=gate1530Target();latest1130Wanted(now);").replace("promise.finally(()=>{}).catch(()=>{});\n // attach finalization to handled promise without any unhandled rejection\n promise.then(()=>{},()=>{}).finally(","handled.finally(")
marker='window.__lazy1030={status()'
warm="window.__warmInteger1830=async(lo,hi)=>{if(gate1530.wanted!==null||latest1130Active.size||predictive1500Enabled)throw Error('warm while busy');const d=dy1530.charts.trap;const sh=d.integer.desc.shards.filter(q=>q.start<=hi&&q.start+q.count-1>=lo);if(sh.reduce((n,q)=>n+q.rawBytes,0)>lazy1030Cache.limit)throw Error('warm range budget');for(const q of sh){const key=lazy1030Key(q);if(gate1530.wanted!==null||latest1130Active.size)throw Error('warm superseded');await lazy1030Cache.load(key,q.rawBytes,()=>fast2030Decode(q,d.m.freeStride))}return {count:sh.length,status:lazy1030Cache.status(),full:sh.every(q=>lazy1030Cache.has(lazy1030Key(q)))}};\n"
assert s0.count(marker)==1;s0=s0.replace(marker,warm+marker)
out=D/'diagnostic-1830-p90-predictive.html';out.write_text(s0);r=dict(scope=__doc__,fixtureSHA=H(out),manifestSHA=H(mp),sourceSHA=H(c.path),integerPackedBytes=v['integer1500']['packedBytes'],reusedIntegerShards=0,decodedBudgetBytes=48*1024*1024);(O/'1830-p90-predictive-build.json').write_text(json.dumps(r,indent=2));print(r)
