"""Necessary projected stock correspondence bounds: exact rational coverage
of every lattice cell along the source point-to-owner straight segment;
unchanged material max singular 2. Fixed true owner position and approved
slide guard's entire designated scapular patch + reserve are used separately.
Distance calculations in projected camera are numerical with conservative
0.1 mm reporting reserve, not a proof of impossibility of all contours."""
from pathlib import Path
import numpy as np,json,importlib.util,sys,vtk,os
from fractions import Fraction as Q
from functools import lru_cache
from types import SimpleNamespace
from scipy.spatial import cKDTree
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
P=Path('../grid1200');O=Path('../grid1230')
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
g=load('g','research/20261231-1000/component-grid1000.py');gm=load('sg','research/20261231-1030/sliding-coupled-patch1030.py')
r=json.load(open(O/'common-visible-correspondence1230.json'));cams={x['view']:x['r']['camera']for x in json.load(open('../cull1030/receipt.json'))['boneReferences']}
rows=[];out=[]
for mode in ['fixed','slide']:
 label=f'commonrefine-{mode}-h12-p000-w2.5';z=np.load(P/(label+'.npz'));cert=json.load(open(P/(label+'-exact-material.json')));assert cert['allPassed']and cert['fieldSHA']==g.H(z['field'].tobytes())
 lo,n,h,occ=z['lo'],z['n'],float(z['step']),z['retained'];L=tuple(Q(float(a)) for a in lo);hh=Q(h)
 @lru_cache(None)
 def coord(p):return tuple((Q(float(p[i]))-L[i])/hh for i in range(3))
 def covered(a,b):
  x=coord(tuple(a));y=coord(tuple(b));d=[y[i]-x[i]for i in range(3)];ts={Q(0),Q(1)}
  for k in range(3):
   if not d[k]:continue
   low,high=sorted([x[k],y[k]])
   for i in range(low.__ceil__(),high.__floor__()+1):
    t=(i-x[k])/d[k]
    if 0<t<1:ts.add(t)
  ts=sorted(ts)
  for s,t in zip(ts[:-1],ts[1:]):
   p=[x[i]+(s+t)*d[i]/2 for i in range(3)];c=[v.__floor__()for v in p]
   # For a line on a lattice plane, either incident retained cell suffices
   # because the same shared continuous field defines that face. Use all
   # possible adjacent cells but no inactive claim.
   import itertools
   opts=[[v-1,v]if p[i].denominator==1 else [v]for i,v in enumerate(c)]
   if not any(all(0<=t[i]<n[i]-1 for i in range(3))and occ[t]for t in itertools.product(*opts)):return False
  return True
 select=(g.owners!=1)if mode=='slide' else np.ones(len(g.owners),bool);ids=g.ids[select];own=g.owners[select];X=g.X[ids];Y=X.copy()
 for k in [1,2]:Y[own==k]=g.transform(X[own==k],k,g.rigs[90])
 tree=cKDTree(X)
 # Project exact guard triangulation into same camera screen plane. Entire
 # patch permitted, and original distance reserve used (not stricter .005).
 guards=[]
 if mode=='slide':
  os.environ['SLIDE_RESERVE_TIGHTEN']='0'
  for c,rad in [(7,20),(8,40)]:
   ch=SimpleNamespace(lo=lo,n=n,h=h);a=gm.Guard(SimpleNamespace(g=g,mode='slide',h=h),c,ch,rad)
   guards.append((c,a))
 for view,cam in cams.items():
  yaw=cam['yaw'];pitch=cam['pitch'];v=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);vx=np.cross([0.,1.,0.],v);vx/=np.linalg.norm(vx);vy=np.cross(v,vx);pr=np.stack([vx,vy,np.zeros(3)])
  patch=[]
  for c,gu in guards:
   poly=vtk.vtkPolyData();poly.DeepCopy(gu.lp.GetDataSet());pv=vtk_to_numpy(poly.GetPoints().GetData()).astype(float)@pr.T;pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(pv),deep=True));poly.SetPoints(pts);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly);loc.BuildLocator();patch.append((c,gu,loc,poly))
  for a in [b for b in r['samples']if b['mode']==mode and b['view']==view and b['sourceDistanceMm']<=.5]:
   x=np.array(a['nativePoint'])/g.S;y=np.array(a['stockPosePoint'])/g.S;dist,nn=tree.query(x,k=min(48,len(X)));best=0.;pin=None;cnt=0;gBest=0.;gPin=None;gc=0
   for d,i in zip(dist,nn):
    if not covered(x,X[i]):continue
    cnt+=1;q=float(np.linalg.norm(pr@(y-Y[i]))-2*d)
    if q>best:best=q;pin=int(ids[i])
   for c,gu,loc,poly in patch:
    _,_,pd=gm.Guard.nearest(loc,pr@y)
    for j,p in enumerate(gu.ids0):
     if not covered(x,g.X[p]):continue
     gc+=1;q=float(pd-gu.target[j]-2*np.linalg.norm(x-g.X[p]))
     if q>gBest:gBest=q;gPin=int(p)
   out.append({'mode':mode,'view':view,'xy':a['xy'],'group':a['group'],'coveredTruePinSegments':cnt,'coveredSlidePinSegments':gc,'truePinLowerMm':best,'slidePatchLowerMm':gBest,'maxLowerMm':max(best,gBest),'truePinWitness':pin,'slidePinWitness':gPin})
  aa=[q for q in out if q['mode']==mode and q['view']==view];rows.append({'mode':mode,'view':view,'samples':len(aa),'truePinBoundOver0.1':sum(a['truePinLowerMm']>.1 for a in aa),'slidePatchBoundOver0.1':sum(a['slidePatchLowerMm']>.1 for a in aa),'combinedBoundOver0.1':sum(a['maxLowerMm']>.1 for a in aa),'medianBoundMm':float(np.median([q['maxLowerMm']for q in aa])),'maxBoundMm':max(q['maxLowerMm']for q in aa)})
  print(rows[-1],flush=True)
(O/'guide-guard-bound1230.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'samples':out,'releaseReady':False},indent=2))
