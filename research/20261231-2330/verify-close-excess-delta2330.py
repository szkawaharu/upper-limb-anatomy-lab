"""Compare deformation-induced close-camera crease excess for identical
source-parent edges on exact decoded static meshes. Source angles and
all topology checked separately from numerical angles. No release."""
from pathlib import Path
import json,gzip,numpy as np,sys,hashlib
D=Path('../grid1400');G=Path('../grid2330');base,cand,ws=sys.argv[1:4];S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();wits=json.load(gzip.open(ws));rows=[]
for k in ['v60DeltMid','v60DeltPost']:
 def load(tag):
  P=D/(tag+'-parts');q=next(r for r in json.load(open(P/'receipt.json'))['rows']if r['id']==k)
  def rd(n,t,h,dim=3):
   b=(P/f'{k}-{n}.bin').read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,dim)
  return rd('source-mm','<f8','sourceMmSHA'),rd('decoded','<f8','decodedSHA'),rd('faces','<u4','facesSHA'),rd('parents','<u4','parentSHA',1).ravel()
 X,A,F,pa=load(base);Z,B,Q,pb=load(cand);assert np.array_equal(X,Z)and np.array_equal(F,Q)and np.array_equal(pa,pb)
 def n(V):
  u=V[F];v=np.cross(u[:,1]-u[:,0],u[:,2]-u[:,0]);return v/np.linalg.norm(v,axis=1)[:,None]
 x0,a,b=n(X),n(A),n(B);r=[]
 for q in wits:
  if q['tag']!=base or q['muscle']!=k or q['excessDeg']<=25 or not int(q['viewBits'])&48:continue
  i,j=q['adjacentFaces'];assert list(map(int,pa[[i,j]]))==q['parents']
  src=float(np.rad2deg(np.arccos(np.clip(np.einsum('i,i->',x0[i],x0[j]),-1,1))));x=float(np.rad2deg(np.arccos(np.clip(np.einsum('i,i->',a[i],a[j]),-1,1))));y=float(np.rad2deg(np.arccos(np.clip(np.einsum('i,i->',b[i],b[j]),-1,1))));assert abs(src-q['sourceDihedralDeg'])<1e-6 and abs(x-q['dihedralDeg'])<1e-6
  r.append(dict(edge=q['edge'],adjacentFaces=q['adjacentFaces'],length=q['sourceLengthMm'],source=src,before=x-src,after=y-src,sameParent=q['sameParent'],views=q['views']))
 summary={}
 for name,group in [('all',r),('internal',[q for q in r if q['sameParent']]),('sourceEdge',[q for q in r if not q['sameParent']])]:
  if group:
   length=sum(q['length']for q in group);summary[name]=dict(count=len(group),improved=sum(q['after']<q['before']-1e-5 for q in group),worsened=sum(q['after']>q['before']+1e-5 for q in group),weightedBefore=sum(q['length']*q['before']for q in group)/length,weightedAfter=sum(q['length']*q['after']for q in group)/length,maxBefore=max(q['before']for q in group),maxAfter=max(q['after']for q in group))
 rows.append(dict(muscle=k,summary=summary,witnesses=r));print(k,summary,flush=True)
(G/(cand+'-close-excess-delta2330.json')).write_text(json.dumps(dict(scope=__doc__,base=base,candidate=cand,rows=rows,releaseReady=False),indent=2))
