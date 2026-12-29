"""Whole 87–90 range changed-trap vs 16 other muscle AABB enclosures under
piecewise-linear interpolation of exact source knots (trap analytic clavicle
pin curvature+F32 envelope). This is not a proof of the nonlinear actual
stock/native lat runtime between knots. Report margin separately."""
import numpy as np,json,hashlib
from pathlib import Path
from scipy.spatial import cKDTree
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1)
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');q=np.load('/tmp/ramp0530.npz');F=p['sourceFaces'];A=p['anglesDeg'];Z=p['nodesWorldFloat32'];Z[:,q['index']]=q['position'];cf=np.flatnonzero(np.isin(F,q['index']).any(1));D=Path('../stage/research/20261230-0530');iv=json.load(open(D/'ramp-nonadjacent-interval0530.json'));assert len(iv['rows'])==96 and not any(x['unresolvedAfter']for x in iv['rows']);err=iv['wholeTrackInflationMm']
def union(V,F):
 lo=np.full((len(F),3),np.inf);hi=-lo.copy()
 for v in V:
  t=v[F].astype(float)/S;lo=np.minimum(lo,t.min(1));hi=np.maximum(hi,t.max(1))
 return lo,hi
lo,hi=union(Z,F[cf]);ac=(lo+hi)/2;ar=N((hi-lo)/2)
src=Path('/tmp/stock-native0530');r=json.load(open(src/'receipt.json'));assert r['allPassed'];rows=[]
def test(name,V,G):
 bl,bh=union(V,G);bc=(bl+bh)/2;br=N((bh-bl)/2);bins=np.frexp(br)[1]
 # Candidate bound includes analytic pin curvature and rounding; other
 # trajectory is explicit linear interpolation + rounding, not actual field.
 # Additional test margin is optional guard, not relaxed threshold.
 res={}
 for margin in [0.,.1,.5,1.,2.,5.]:
  pad=err+0.0001+margin;count=0
  for b in np.unique(bins):
   ids=np.flatnonzero(bins==b);ok=((bl[ids]<=hi.max(0)+pad)&(lo.min(0)<=bh[ids]+pad)).all(1);ids=ids[ok]
   if not len(ids):continue
   tree=cKDTree(bc[ids]);upper=br[ids].max()
   for k in range(0,len(cf),400):
    ii0=np.arange(k,min(k+400,len(cf)));ls=tree.query_ball_point(ac[ii0],ar[ii0]+upper+np.sqrt(3)*pad+1e-7);ii=np.repeat(ii0,[len(x)for x in ls]);jj=ids[np.concatenate([np.asarray(x,int)for x in ls])];ok=((lo[ii]<=bh[jj]+pad)&(bl[jj]<=hi[ii]+pad)).all(1);count+=int(ok.sum())
  res[str(margin)]=count
  if count>0:break
 rr={'muscle':name,'extraMarginTestPairs':res,'lastZeroMarginMm':max([float(k)for k,v in res.items()if not v],default=None)};rows.append(rr);print(rr,flush=True)
 for x in rows:assert x['extraMarginTestPairs']['0.0']==0
(D/'ramp-neighbor-linear-envelope0530.json').write_text(json.dumps({'scope':__doc__,'trapBoundMm':err,'otherLinearRoundingMm':.0001,'rows':rows,'releaseReady':False},indent=2))
for muscle in r['source']:
 name=muscle['id']
 if name in ['v59TrapUpper','v59Lat']:continue
 f=muscle['files']['faces'];raw=(src/'reference'/f['name']).read_bytes();assert H(raw)==f['sha'];G=np.frombuffer(raw,'<u4').reshape(-1,3)
 V=[]
 for x in r['poses']:
  y=x['files'][name];b=(src/y['name']).read_bytes();assert H(b)==y['sha'];V.append(np.frombuffer(b,'<f4').reshape(-1,3))
 test(name,V,G)
f=Path('/tmp/latposes0530/faces.u32').read_bytes();assert H(f)=='2418f315928ce002cf3e18abb768ffe835a3d6b8c57db4f1915da4716bc6faff';G=np.frombuffer(f,'<u4').reshape(-1,3);refs={r['angle']:r['sha']for r in json.load(open('research/20261230-0230/field-reference-hashes0200.json'))};V=[]
for a in A:
 b=Path('/tmp/latposes0530/'+str(float(a)).removesuffix('.0')+'.f32').read_bytes();assert H(b)==refs[a];V.append(np.frombuffer(b,'<f4').reshape(-1,3))
test('nativeLat',V,G);assert len(rows)==16
(D/'ramp-neighbor-linear-envelope0530.json').write_text(json.dumps({'scope':__doc__,'trapBoundMm':err,'otherLinearRoundingMm':.0001,'rows':rows,'complete':True,'releaseReady':False},indent=2))
