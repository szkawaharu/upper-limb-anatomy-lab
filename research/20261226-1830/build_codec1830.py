"""Exact chart codec integration in isolated diagnostic copies (not public)."""
from native_codec_benchmark1800 import *
from research.native_free_frame import _pack
import re
O=P('recovery1226-1830/work'); D=P('user-review-1222/2300/v7-code-fixture/dist')
B=D/'diagnostic-1730-p90-trap80.html'; M=D/'ac-1730-p90-trap80/manifest.json'
p=P('recovery1226-1730/work/next80/1730-p90-trap-0-80-final-joined.npz')
z=np.load(p); A=z['anglesDeg']; Q=z['nodesWorldFloat32']; ids=free_components(z['classes'])
q=np.ascontiguousarray(Q.reshape(len(Q),-1).view('<u4')[:,ids])
H=lambda b:hashlib.sha256(b).hexdigest()
m0=json.loads(M.read_text()); v0=m0['charts']['trap']; assert A.tolist()==v0['angles']
assert len(ids)==v0['freeStride']; old={s['start']:s for s in v0['positions']['shards']}
summary=json.loads(P('recovery1226-1800/work/1800-codec-full80-summary.json').read_text());assert summary['sourceSHA']==H(p.read_bytes())
worker_re=r'new Blob\(\[("(?:[^"\\]|\\.)*")\],\{type:\x27text/javascript\x27\}\)'
html=B.read_text(); matches=list(re.finditer(worker_re,html)); matches=[x for x in matches if 'obsolete native shard' in x.group(1)];assert len(matches)==1
match=matches[0];orig=json.loads(match.group(1))
new=orig.replace("const t=performance.now(),r=await fetch(url,{signal:ctl.signal}),packed=await r.arrayBuffer();", """const t=performance.now();
 const supported=['xor-gzip','xor-shuffle-gzip','delta-spatial-shuffle-gzip','spatial-temporal2-shuffle-gzip'];
 if(!supported.includes(c.encoding)||!Number.isSafeInteger(stride)||stride<=0||!Number.isSafeInteger(c.count)||c.count<1||!Number.isSafeInteger(c.rawBytes)||c.rawBytes!==stride*c.count*4||c.rawBytes>96*1024*1024||!Number.isSafeInteger(c.bytes)||c.bytes<1||c.bytes>96*1024*1024)throw Error('unsupported codec or invalid layout');
 if(c.encoding==='spatial-temporal2-shuffle-gzip'&&(stride%3||c.count<2))throw Error('predictor layout');
 const r=await fetch(url,{signal:ctl.signal}),packed=await r.arrayBuffer();""")
new=new.replace("let raw=await new Response(new Blob([packed]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();check();", """const reader=new Blob([packed]).stream().pipeThrough(new DecompressionStream('gzip')).getReader();
 const dest=new Uint8Array(c.rawBytes);let at=0;
 try{while(true){check();const {done,value}=await reader.read();check();if(done)break;if(at+value.length>dest.length)throw Error('bounded decompression overflow');dest.set(value,at);at+=value.length}}
 catch(e){await reader.cancel().catch(()=>{});throw e}finally{reader.releaseLock()}
 if(at!==dest.length)throw Error('unpacked layout');
 let raw=dest.buffer;check();""")
new=new.replace("c.encoding==='delta-spatial-shuffle-gzip'){const a=", "c.encoding==='delta-spatial-shuffle-gzip'||c.encoding==='spatial-temporal2-shuffle-gzip'){const a=")
new=new.replace("if(c.encoding==='delta-spatial-shuffle-gzip'){const z=", """if(c.encoding==='spatial-temporal2-shuffle-gzip'){
  for(let i=0;i<u.length;i++)u[i]=((u[i]>>>1)^-(u[i]&1))>>>0;
  for(let k=1;k<c.count;k++)for(let j=0;j<stride;j++){const i=k*stride+j;u[i]=(k===1?u[i]+u[i-stride]:u[i]+2*u[i-stride]-u[i-2*stride])>>>0}
  for(let k=0;k<c.count;k++)for(let j=3;j<stride;j++){const i=k*stride+j;u[i]=(u[i]+u[i-3])>>>0}
 }else if(c.encoding==='delta-spatial-shuffle-gzip'){const z=""")
assert new!=orig and 'bounded decompression overflow' in new and 'u[i-2*stride]' in new and 'unsupported codec' in new
(O/'native-worker-1830.js').write_text(new); (O/'native-worker-original.js').write_text(orig)
for candidate in [False,True]:
 name='ac-1830-p90-codec-'+('new' if candidate else 'old'); C=D/name; C.mkdir(exist_ok=True);m=json.loads(M.read_text());v=m['charts']['trap'];shards=[]; reused=0
 for k in range(0,len(q),4):
  u=q[k:k+4];raw=u.tobytes();rsha=H(raw);s=old[k]
  if not candidate and s['rawSHA']==rsha and s['count']==len(u): assert H((D/s['file']).read_bytes())==s['sha'];shards.append(s);reused+=1;continue
  if candidate:
   enc='spatial-temporal2-shuffle-gzip';x=temporal_spatial(u,2);b=gzip.compress(x.view('u1').reshape(-1,4).T.copy().tobytes(),compresslevel=4,mtime=0)
   d=np.frombuffer(gzip.decompress(b),'u1').reshape(4,-1).T.copy().view('<u4').reshape(u.shape);assert np.array_equal(invert(d,2),u)
   assert len(b)==summary['rows'][k//4]['new']
  else: enc,b=min([(e,_pack(u,e))for e in ['xor-shuffle-gzip','delta-spatial-shuffle-gzip']],key=lambda x:len(x[1]))
  f=C/(H(b)+'.gz');f.write_bytes(b);shards.append(dict(file='./'+name+'/'+f.name,sha=H(b),bytes=len(b),rawBytes=u.nbytes,rawSHA=rsha,start=k,count=len(u),encoding=enc))
 v.update(sourceSHA=H(p.read_bytes()),fullPositionSHA=H(Q.tobytes()),positions=dict(bytes=q.nbytes,sha=H(q.tobytes()),shards=shards,packedBytes=sum(x['bytes']for x in shards)))
 # Full exact-shard source is pinned independently. Old worker + old manifest unchanged except the final repaired chart.
 m['scope']='Research diagnostic final 0–80 exact chart, '+('new guarded codec' if candidate else 'old codec baseline')
 mp=C/'manifest.json';mp.write_text(json.dumps(m,indent=2));s=html.replace('./ac-1730-p90-trap80/manifest.json','./'+name+'/manifest.json').replace(H(M.read_bytes()),H(mp.read_bytes()))
 if candidate:s=s.replace(match.group(1),json.dumps(new),1)
 # expose only test-only worker read function for integrity negative controls
 s=s.replace('window.__fast2030Stats=()=>fast2030Stats.slice();','window.__fast2030Stats=()=>fast2030Stats.slice();window.__codec1830Decode=(c,stride)=>fast2030Decode(c,stride);')
 out=D/('diagnostic-1830-codec-'+('new' if candidate else 'old')+'.html');out.write_text(s)
 print(name,len(shards),reused,v['positions']['packedBytes'],H(mp.read_bytes()),H(out.read_bytes()),flush=True)
