"""Necessary visual-target bound on exact owner points under the unchanged
material upper stretch of 2. For every sampled native point, consider
straight source segment to nearby true pins only when all traversed lattice
cells are retained and all their tets are material-certified. Projected stock
point farther than 2x segment from posed pin cannot be matched exactly.
Conservative numerical DDA with endpoint and midpoint cell checks; only
strictly positive gaps with numerical safety reserve are reported. No
clinical truth or impossibility of any other contour solution."""
from pathlib import Path
import numpy as np,json,importlib.util
from scipy.spatial import cKDTree
P=Path('../grid1200');O=Path('../grid1230')
spec=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
r=json.load(open(O/'common-visible-correspondence1230.json'));cams={x['view']:x['r']['camera']for x in json.load(open('../cull1030/receipt.json'))['boneReferences']}
rows=[];out=[]
for mode in ['fixed','slide']:
 label=f'commonrefine-{mode}-h12-p000-w2.5';z=np.load(P/(label+'.npz'));cert=json.load(open(P/(label+'-exact-material.json')));assert cert['allPassed']and cert['fieldSHA']==g.H(z['field'].tobytes())
 lo,n,h,occ=z['lo'],z['n'],float(z['step']),z['retained'];ids=g.ids[ (g.owners!=1) if mode=='slide' else np.ones(len(g.owners),bool)];own=g.owners[(g.owners!=1) if mode=='slide' else np.ones(len(g.owners),bool)]
 X=g.X[ids];Y=X.copy()
 for k in [1,2]:Y[own==k]=g.transform(X[own==k],k,g.rigs[90])
 tree=cKDTree(X)
 def covered(a,b):
  d=b-a;x=(a-lo)/h;y=(b-lo)/h;ts=[0.,1.]
  for k in range(3):
   if abs(d[k])<1e-12:continue
   for i in range(int(np.ceil(min(x[k],y[k]))),int(np.floor(max(x[k],y[k])))+1):
    t=(i-x[k])/(y[k]-x[k])
    if 0<t<1:ts.append(t)
  ts=np.unique(ts);t=(ts[:-1]+ts[1:])*.5;p=x[None]+t[:,None]*(y-x);c=np.floor(p).astype(int)
  if np.any(c<0) or np.any(c>=n-1):return False
  # Conservative reject exact/near grid-plane coincidences that cannot be
  # unambiguously classified, even if adjacent chart is continuous.
  if np.any(np.abs(p-np.round(p))<1e-9):return False
  return bool(occ[tuple(c.T)].all())
 for a in [b for b in r['samples']if b['mode']==mode and b['sourceDistanceMm']<=.5]:
  x=np.array(a['nativePoint'])/g.S;y=np.array(a['stockPosePoint'])/g.S;cam=cams[a['view']];yaw=cam['yaw'];pitch=cam['pitch'];v=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);pr=np.eye(3)-np.outer(v,v)
  dist,nn=tree.query(x,k=min(48,len(X)));best=0.;pin=None;cnt=0
  for d,i in zip(dist,nn):
   if not covered(x,X[i]):continue
   cnt+=1;q=float(np.linalg.norm(pr@(y-Y[i]))-2*d)
   if q>best:best=q;pin=int(ids[i])
  out.append({'mode':mode,'view':a['view'],'xy':a['xy'],'group':a['group'],'coveredStraightOwnerSegments':cnt,'lowerProjectedErrorMm':best,'witnessPin':pin})
 for v in cams:
  a=[q for q in out if q['mode']==mode and q['view']==v];rows.append({'mode':mode,'view':v,'samples':len(a),'withCoveredPin':sum(q['coveredStraightOwnerSegments']>0 for q in a),'lowerErrorOver0.1Mm':sum(q['lowerProjectedErrorMm']>.1 for q in a),'medianLowerErrorMm':float(np.median([q['lowerProjectedErrorMm']for q in a])),'maxLowerErrorMm':max(q['lowerProjectedErrorMm']for q in a)})
(O/'guide-bound1230.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'samples':out,'releaseReady':False},indent=2));print(rows)
