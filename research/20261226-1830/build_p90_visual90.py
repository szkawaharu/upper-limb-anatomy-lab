"""Research-only same-body candidate 80–90 extension. Original verified
codec baseline is used, not the still-experimental compressed worker."""
from pec_chart2030 import *
from research.native_free_frame import _pack,_unzigzag
import gzip
O=P('recovery1226-1830/work/next90');R=P('recovery1226-1730/work/next80');D=P('user-review-1222/2300/v7-code-fixture/dist')
M=D/'ac-1830-p90-codec-old/manifest.json';B=D/'diagnostic-1830-codec-old.html';C=D/'ac-1830-p90-trap90';C.mkdir(exist_ok=True);m=J(M);v=m['charts']['trap'];a=PecChart(R/'1730-p90-trap-0-80-final-joined.npz');b=PecChart(O/'1830-p90-trap-80-90-smallface.npz')
assert np.array_equal(a.Q[-1],b.Q[0])and np.array_equal(a.X,b.X)and np.array_equal(a.C,b.C)and np.array_equal(a.F,b.F)
A=np.r_[a.A,b.A[1:]];Q=np.concatenate([a.Q,b.Q[1:]]);p=O/'1830-p90-trap-0-90-joined.npz';np.savez_compressed(p,rest=a.X,sourceFaces=a.F,classes=a.C,anglesDeg=A,nodesWorldFloat32=Q);HB=lambda b:hashlib.sha256(b).hexdigest();ids=np.flatnonzero(np.repeat(a.C==0,3));q0=Q.reshape(len(A),-1).view('<u4');oldHash=hashlib.sha256();allHash=hashlib.sha256();oldCount=len(a.A);assert v['sourceSHA']==H(a.path);del a.Q,b.Q
for k in range(0,oldCount,4):oldHash.update(np.ascontiguousarray(q0[k:min(k+4,oldCount)][:,ids]).tobytes())
assert oldHash.hexdigest()==v['positions']['sha']
oldShards={x['start']:x for x in v['positions']['shards']};shards=[];first=0
for j in range(0,len(q0),4):
 u=np.ascontiguousarray(q0[j:j+4][:,ids]);allHash.update(u.tobytes());sh=oldShards.get(j)
 if sh and sh['count']==len(u) and sh['rawSHA']==HB(u.tobytes()) and H(D/sh['file'])==sh['sha']:
  shards.append(sh);first+=1;continue
 opts=[(e,_pack(u,e))for e in ['xor-shuffle-gzip','delta-spatial-shuffle-gzip']];enc,buf=min(opts,key=lambda x:len(x[1]));f=C/(HB(buf)+'.gz');f.write_bytes(buf);r=np.frombuffer(gzip.decompress(buf),'u1').reshape(4,-1).T.copy().view('<u4').reshape(len(u),len(ids))
 if enc=='xor-shuffle-gzip':
  for i in range(1,len(u)):r[i]^=r[i-1]
 else:
  q=r[0].reshape(-1,3);q[1:]=_unzigzag(q[1:]);np.cumsum(q,axis=0,dtype='<u4',out=q);r[1:]=_unzigzag(r[1:]);np.cumsum(r,axis=0,dtype='<u4',out=r)
 assert np.array_equal(r,u);shards.append(dict(file='./'+C.name+'/'+f.name,sha=HB(buf),bytes=len(buf),rawBytes=u.nbytes,rawSHA=HB(u.tobytes()),start=j,count=len(u),encoding=enc))
 if j%40==0:print('shard',j,len(q0),flush=True)
v.update(sourceSHA=H(p),fullPositionSHA=hashlib.sha256(memoryview(Q).cast('B')).hexdigest(),angles=A.tolist(),positions=dict(bytes=len(q0)*len(ids)*4,sha=allHash.hexdigest(),shards=shards,packedBytes=sum(x['bytes']for x in shards)))
m['scope']=__doc__;m['pivotSHA']=H(O/'1830-p90-no-pivot-adjustment.json');mp=C/'manifest.json';mp.write_text(json.dumps(m,indent=2));s0=B.read_text().replace('./ac-1830-p90-codec-old/manifest.json','./'+C.name+'/manifest.json').replace(H(M),H(mp)).replace("e>=0&&e<=80","e>=0&&e<=90").replace("range:[0,80]","range:[0,90]")
out=D/'diagnostic-1830-p90-trap90.html';out.write_text(s0);rec=dict(scope=__doc__,fixtureSHA=H(out),manifestSHA=H(mp),candidateSHA=H(p),extensionSHA=H(b.path),priorSHA=H(a.path),reusedShards=first,packedBytes=v['positions']['packedBytes']);(O/'1830-p90-visual90-build.json').write_text(json.dumps(rec,indent=2));print(rec,flush=True)
