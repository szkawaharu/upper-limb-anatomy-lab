"""All 33 exact corrected trapezius and two native temporal candidate mesh
knots; whole-track triangle AABB union with explicit separation margin.
Applies to piecewise-linear world-coordinate chords only."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
R=Path('research');D=Path('../../work0930/results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
p=np.load('/tmp/native85-87-0630.npz');B=p['nodesWorldFloat32'];ld=np.load(R/'20261230-0630/lower-opt-delta0630.npz');assert str(ld['candidateSHA'])=='b8de2c44ad8c0093d676f69e1de60cef1dee1b6b808993cec551270362be3ead';V=B[:,ld['baseIndices']].copy();V.view('<u4')[:,np.searchsorted(ld['baseIndices'],ld['index'])]^=ld['xor'];assert [H(v.tobytes())for v in V]==list(ld['frameSHA']);B[:,ld['baseIndices']]=V;sel=p['anglesDeg']>=86;T=B[sel];A=p['anglesDeg'][sel];assert len(A)==33
F=p['sourceFaces'];G=np.fromfile('/tmp/native-lat-lower0630/faces.u32','<u4').reshape(-1,3);q=np.load('../results/serratus-native-repaired-870700.npz');J=q['faces'];n=len(np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3));L=[];U=[];r=json.load(open(D/'guard-temporal-area-full0930.json'))['rows']
for x,a in zip(r,A):
 assert x['angle']==a;v=np.fromfile(D/'temporal-area-knots'/f'candidate-{a:g}.f32','<f4').reshape(-1,3);assert H(v.tobytes())==x['candidateSHA'];L.append(v[:n]);U.append(v[n:])
def union(v,f):
 lo=np.full((len(f),3),np.inf);hi=-lo.copy()
 for a in v:
  t=a[f].astype(float)/S;lo=np.minimum(lo,t.min(1));hi=np.maximum(hi,t.max(1))
 return lo,hi
lo,hi=union(T,F);rows=[]
for name,W,K in [('lat',L,G),('serratus',U,J)]:
 bl,bh=union(W,K);ac=(lo+hi)/2;ar=N((hi-lo)/2);bc=(bl+bh)/2;br=N((bh-bl)/2);bins=np.frexp(br)[1];counts={}
 for m in [0.,.1,.25,.5,1.,2.,5.]:
  n=0;pad=m+.0002
  for b in np.unique(bins):
   ids=np.flatnonzero(bins==b);ok=((bl[ids]<=hi.max(0)+pad)&(lo.min(0)<=bh[ids]+pad)).all(1);ids=ids[ok]
   if not len(ids):continue
   tree=cKDTree(bc[ids]);upper=br[ids].max();si=np.flatnonzero(((lo<=bh[ids].max(0)+pad)&(bl[ids].min(0)<=hi+pad)).all(1))
   for k in range(0,len(si),400):
    ii0=si[k:k+400];ls=tree.query_ball_point(ac[ii0],ar[ii0]+upper+np.sqrt(3)*pad+1e-7);ii=np.repeat(ii0,[len(x)for x in ls]);jj=ids[np.concatenate([np.asarray(x,int)for x in ls])];n+=int(((lo[ii]<=bh[jj]+pad)&(bl[jj]<=hi[ii]+pad)).all(1).sum())
  counts[str(m)]=n;print(name,m,n,flush=True)
  if n:break
 rows.append({'muscle':name,'faces':len(K),'trapFaces':len(F),'counts':counts,'lastZeroMarginMm':max([float(k)for k,v in counts.items()if not v],default=None)})
(D/'guard-area-trap-union0930.json').write_text(json.dumps({'scope':__doc__,'poses':len(A),'rows':rows,'releaseReady':False},indent=2))
