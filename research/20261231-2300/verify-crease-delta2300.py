"""Exact decoded source-conforming mesh targeted visible seam angle
comparison. The source/face/parent identity is independently checked;
geometry angle numerical, not anatomical acceptance. No release."""
from pathlib import Path
import json,gzip,numpy as np,sys,hashlib
D=Path('../grid1400');G=Path('../grid2300');base,cand,ws=sys.argv[1:4];S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();wits=json.load(gzip.open(ws));rows=[]
for k in ['v60DeltMid','v60DeltPost']:
 def load(tag):
  P=D/(tag+'-parts');q=next(r for r in json.load(open(P/'receipt.json'))['rows']if r['id']==k)
  def rd(n,t,h,dim=3):
   b=(P/f'{k}-{n}.bin').read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,dim)
  return rd('source-mm','<f8','sourceMmSHA'),rd('decoded','<f8','decodedSHA')/S,rd('faces','<u4','facesSHA'),rd('parents','<u4','parentSHA',1).ravel()
 X,A,F,pa=load(base);Z,B,Q,pb=load(cand);assert np.array_equal(X,Z)and np.array_equal(F,Q)and np.array_equal(pa,pb)
 def n(V):
  u=V[F];v=np.cross(u[:,1]-u[:,0],u[:,2]-u[:,0]);return v/np.linalg.norm(v,axis=1)[:,None]
 a,b=n(A),n(B);r=[]
 for q in wits:
  if q['tag']!=base or q['muscle']!=k or q['dihedralDeg']<=45:continue
  i,j=q['adjacentFaces'];assert pa[i]==pa[j]==q['parent'];x=float(np.rad2deg(np.arccos(np.clip(a[i]@a[j],-1,1))));y=float(np.rad2deg(np.arccos(np.clip(b[i]@b[j],-1,1))));assert abs(x-q['dihedralDeg'])<1e-6
  r.append(dict(edge=q['edge'],adjacentFaces=q['adjacentFaces'],length=q['sourceLengthMm'],before=x,after=y,views=q['views']))
 if r:
  length=sum(q['length']for q in r);summary=dict(count=len(r),improved=sum(q['after']<q['before']-1e-5 for q in r),worsened=sum(q['after']>q['before']+1e-5 for q in r),unchanged=sum(abs(q['after']-q['before'])<=1e-5 for q in r),weightedBefore=sum(q['length']*q['before']for q in r)/length,weightedAfter=sum(q['length']*q['after']for q in r)/length,maxBefore=max(q['before']for q in r),maxAfter=max(q['after']for q in r))
 else:summary=dict(count=0)
 rows.append(dict(muscle=k,summary=summary,witnesses=r));print(k,summary,flush=True)
(G/(cand+'-target-seam-delta.json')).write_text(json.dumps(dict(scope=__doc__,base=base,candidate=cand,rows=rows,releaseReady=False),indent=2))
