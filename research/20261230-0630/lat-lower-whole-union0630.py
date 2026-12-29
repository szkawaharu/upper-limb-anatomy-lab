"""Full source upper-trapezius vs all native lat triangles at 86–87;
whole-track AABB union under piecewise-linear proxy with explicit margin.
Actual nonlinear lat quarters separately measured, no full nonlinear proof."""
import numpy as np,json,hashlib
from pathlib import Path
from scipy.spatial import cKDTree
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
D=Path('../results');p=np.load(D/'native-trap-p90-85-87-exact.npz');qpath=D/'lower-join-optimized0630.npz';q=np.load(qpath);F=p['sourceFaces'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];B[:,q['index']]=q['position'];V=B[A>=86];A=A[A>=86];rec=json.load(open(D/'lat-lower-native0630.json'));G=np.fromfile('/tmp/native-lat-lower0630/faces.u32','<u4').reshape(-1,3);assert H(G.tobytes())==rec['faceSHA'];lat=[]
for r,a in zip(rec['rows'],A):
 assert r['angle']==a;raw=(Path('/tmp/native-lat-lower0630')/r['file']).read_bytes();assert H(raw)==r['sha'];lat.append(np.frombuffer(raw,'<f4').reshape(-1,3))
def union(v,f):
 lo=np.full((len(f),3),np.inf);hi=-lo.copy()
 for a in v:
  t=a[f].astype(float)/S;lo=np.minimum(lo,t.min(1));hi=np.maximum(hi,t.max(1))
 return lo,hi
lo,hi=union(V,F);bl,bh=union(lat,G);ac=(lo+hi)/2;ar=N((hi-lo)/2);bc=(bl+bh)/2;br=N((bh-bl)/2);bins=np.frexp(br)[1]
# use entire AABB region quick exclusion first
print('whole mesh box gap',np.maximum(np.maximum(lo.min(0)-bh.max(0),bl.min(0)-hi.max(0)),0),flush=True)
counts={}
for m in [0.,.1,.25,.5,1.,2.,5.]:
 n=0;pad=m+.0002
 for b in np.unique(bins):
  ids=np.flatnonzero(bins==b);ok=((bl[ids]<=hi.max(0)+pad)&(lo.min(0)<=bh[ids]+pad)).all(1);ids=ids[ok]
  if not len(ids):continue
  tree=cKDTree(bc[ids]);upper=br[ids].max();si=np.flatnonzero(((lo<=bh[ids].max(0)+pad)&(bl[ids].min(0)<=hi+pad)).all(1))
  for k in range(0,len(si),400):
   ii0=si[k:k+400];ls=tree.query_ball_point(ac[ii0],ar[ii0]+upper+np.sqrt(3)*pad+1e-7);ii=np.repeat(ii0,[len(x)for x in ls]);jj=ids[np.concatenate([np.asarray(x,int)for x in ls])];n+=int(((lo[ii]<=bh[jj]+pad)&(bl[jj]<=hi[ii]+pad)).all(1).sum())
 counts[str(m)]=n;print(m,n,flush=True)
 if n:break
out={'scope':__doc__,'trapSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'latReceiptSHA':H((D/'lat-lower-native0630.json').read_bytes()),'trapFaces':len(F),'latFaces':len(G),'poses':len(A),'counts':counts,'lastZeroMarginMm':max([float(k)for k,v in counts.items()if not v],default=None),'releaseReady':False};(D/'lat-lower-whole-union0630.json').write_text(json.dumps(out,indent=2));print(out)
