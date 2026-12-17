"""Compare cheap candidate surfaces in a tiny angle patch; do not adopt any."""
from hashlib import sha256
from pathlib import Path
import json,sys,numpy as np
root=Path('../../midrange-audit/visual-local');sys.path.insert(0,str(root))
from material_pose import boundary_targets
H=lambda p:sha256(Path(p).read_bytes()).hexdigest()
read=lambda p:json.loads(Path(p).read_text())
p=Path('e24-plane64-candidate'); cert=read(p/'independent'/'summary.json')
f=p/'path.npz'; assert H(f)==cert['pathSha256'] and cert['allThreeGeometryChecksPassed'] and not cert['releaseEligible']
g=Path('e24-p66-checked-path-recovered/path.npz');assert H(g)=='3e52fbb613c20db942006ed8e6451accabe91edf798b640aef4b949820c8df7d'
r=root/'test-results/pilot/reference/cage.npz';assert H(r)=='e42a0db7fb3613d57811af8825e56440053ce185ef61beaf99a3759fabfb8378'
sx=Path('cross-e23-plane65to66-projected.npz');assert H(sx)=='06976e18854acfe15b027e21d569defa97eec79e0b57cb92c16a632a74619d31'
fixture=Path('e23-integer-slider-ci-parts/e23-integer-slider-pose-arrays.npz')
with np.load(f,allow_pickle=False) as l,np.load(g,allow_pickle=False) as h,np.load(r,allow_pickle=False) as c,np.load(sx,allow_pickle=False) as s,np.load(fixture,allow_pickle=False) as j:
 R=c['sourcePoints'];C=c['classes'][:len(R)];T=c['tets'];ctr=c['centerWorld'];scale=float(c['worldUnitsPerMm']);F=c['sourceFaces']
 for z in [l,h,s,j]:np.testing.assert_array_equal(z['sourceFaces'],F)
 low=l['nodes'];high=h['nodes'];ax=l['axes'];hx=h['axes']
 np.testing.assert_array_equal(high[0],s['nodes'][-1]);np.testing.assert_array_equal(low[0],j['vertices'][0])
 middle=s['nodes'][0];offset=middle-(high[0]+low[0])*.5
fixed=np.flatnonzero(C>=0);assert len(fixed)==10616 and len(T)==80265
trunk=dict(q=[0,0,0,1],p=[0]*3,rest=[0]*3)
simple=lambda x:np.einsum('ij,ij->i',x[T[:,1]]-x[T[:,0]],np.cross(x[T[:,2]]-x[T[:,0]],x[T[:,3]]-x[T[:,0]]))
den=simple(R);assert den.min()>0
rigPath='e24-nearby-grid-rig-diagnostic.json'
rig=read(rigPath);assert rig['signature']=='fnv1a32-6fa804f7'
result=[]
for s in rig['rows']:
 e=s['e']; p=s['p']; [i]=np.flatnonzero(ax==e); [j]=np.flatnonzero(hx==e)
 exact=boundary_targets(R,fixed,C,dict(a=trunk,b=s['clavicle']),ctr,scale)
 t=(p-64)/2
 u=(1-t)*low[i]+t*high[j]
 use=[('edge-linear',u),('seed-midshape-curvature',u+4*t*(1-t)*offset)]
 for name,y in use:
  if p in (64,66):
   np.testing.assert_array_equal(y[fixed],exact)
  y[fixed]=exact
  v=simple(y)/den
  result.append(dict(elev=e,plane=p,mode=name,outside=int(np.count_nonzero((v<.95)|(v>1.05))),inverted=int(np.count_nonzero(v<=0)),detRange=[float(v.min()),float(v.max())]))
interior=[x for x in result if x['elev']>23 and 64<x['plane']<66]
out=dict(scope='Comparison of two unaccepted predictors at 12 interior-and-upper-edge samples of the adjacent plane-64/plane-66 patch only. No contact, surface, continuous volume or publication approval.',currentPathSha256=H(f),neighborPathSha256=H(g),rigSHA256=H(rigPath),gridSampleCount=12,measures=result,stats={name:dict(totalOutside=sum(v['outside'] for v in interior if v['mode']==name),worstOutside=max(v['outside'] for v in interior if v['mode']==name)) for name in ['edge-linear','seed-midshape-curvature']},releaseEligible=False)
Path('e24-nearby-grid-diagnostic.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out['stats']))
