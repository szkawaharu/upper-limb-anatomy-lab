"""Exact replay of original low p90 chart, independent of historical module imports."""
from pathlib import Path as P
import numpy as np, hashlib,json,zstandard as z
H=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
J=lambda p:json.load(open(p))
D=P('user-review-1222/0730');bp=D/'0900-p57-0-79.5-merged-geometry.npz';a=np.load(bp);X=a['rest']+a['center'];F=a['sourceFaces'];w=np.load(D/'0930-nearby-plane-fixed-weight.npz')['weight'];C=np.where(w==0,1,np.where(w==1,2,0)).astype(np.uint8)
# Dtype must be exact; same historical layout, no unverified outputs.
def save(p,A,Q,h,classes=C):
 p=P(p);tmp=p.with_suffix('.0500-temp.npz');np.savez_compressed(tmp,rest=X,sourceFaces=F,classes=classes,anglesDeg=A,nodesWorldFloat32=Q);actual=H(tmp);print(p,actual,h,actual==h,flush=True)
 assert actual==h,(p,classes.dtype);tmp.replace(p)
def recover(stem):
 stem=P(stem);r=J(stem.with_suffix('.json'));p=P(r['sourcePath']);assert H(p)==r['sourceSHA'];v=np.load(p);Q=v['nodesWorldFloat32'];A=v['anglesDeg'];ix=r['indices']
 if ix is not None:Q=Q[ix];A=A[ix]
 ids=r['vertices'];a=np.ascontiguousarray(Q[:,ids]).view('<u4');assert list(a.shape)==r['shape'];raw=stem.with_suffix('.zst').read_bytes();assert hashlib.sha256(raw).hexdigest()==r['packedSHA'];raw=z.ZstdDecompressor().decompress(raw,max_output_size=a.nbytes);u=np.frombuffer(raw,'u1').reshape(4,-1).T.copy().view('<u4').reshape(a.shape)
 if r['mode']=='xor':q0=a^u
 else:
  d=(u>>np.uint32(1))^(-(u&np.uint32(1)).astype('<u4'))
  if r['mode']=='temporal-delta':d=np.cumsum(d,axis=0,dtype='<u4')
  else:assert r['mode']=='delta'
  q0=a+d
 q=Q.copy();q[:,ids]=q0.view('<f4');save(r['candidatePath'],A,q,r['candidateSHA'])
def join(a,b,p,proof):
 a=np.load(a);b=np.load(b);assert np.array_equal(a['nodesWorldFloat32'][-1],b['nodesWorldFloat32'][0]);assert all(np.array_equal(a[k],b[k])for k in ['rest','sourceFaces','classes'])
 save(p,np.r_[a['anglesDeg'],b['anglesDeg'][1:]],np.concatenate([a['nodesWorldFloat32'],b['nodesWorldFloat32'][1:]]),J(P(proof))['candidateSHA'])
if __name__=='__main__':
 T=P('recovery1300/work');U=P('recovery1400/work')
 for n in ['1300-p90-trap-sparse','1300-p90-trap-extension-sparse','1300-p90-C1-sparse']:recover(T/n)
 join(T/'1300-p90-trap-0-10-initial.npz',T/'1300-p90-C1-r2-a0.06.npz',T/'1300-p90-trap-0-15-joined.npz',T/'1300-p90-trap-0-15-own-proof.json')
 for n in ['1400-p90-trap25-base-sparse','1400-p90-trap25-early-sparse']:recover(U/n)
 join(T/'1300-p90-trap-0-15-joined.npz',U/'1400-p90-C1-early-r1.5-a0.04.npz',U/'1400-p90-trap-0-25-joined.npz',U/'1400-p90-trap-0-25-own-proof.json')
