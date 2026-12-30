"""Exact source-owner groups are rigid, so adverse signed distances at pinned
vertices cannot be removed by surface ARAP while retaining these constraints.
Numerical signed-distance diagnosis on closed source bones; not clinical."""
from pathlib import Path
import numpy as np,json,re,vtk
from scipy.spatial.transform import Rotation as R
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
S=.00555;P=Path('/tmp/gh-composite-stock0830');O=Path('work0830/results');L=O/'lift';A=O/'raw';B=Path('work0700/results/shoulder-rig-bones');T=Path('work0800/results/gh-torso');N=lambda x:np.linalg.norm(x,axis=-1);out=[]
bones=json.load(open(O/'composite-input0830.json'))['rows'][0]['bones'];raw=['v60DeltAnt','v60DeltMid','v60DeltPost'];specs={x['id']:x for x in json.load(open(A/'receipt.json'))['rows']};stat=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',Path('work0330/repo/index.html').read_text()).group(1));parts={}
def transform(X,b):return R.from_quat(b['q']).apply(X-np.array(b['rest'])/S)+np.array(b['p'])/S
def inverse(X,b):return R.from_quat(b['q']).inv().apply(X-np.array(b['p'])/S)+np.array(b['rest'])/S
def make(k,V,F,b):
 V=V.astype(float)/S
 pp=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V,deep=True));pp.SetPoints(pt);cl=vtk.vtkCellArray();cl.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));pp.SetPolys(cl)
 ed=vtk.vtkFeatureEdges();ed.SetInputData(pp);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0
 di=vtk.vtkImplicitPolyDataDistance();di.SetInput(pp);Y=transform(V,b)if b else V;parts[k]={'lo':V.min(0),'hi':V.max(0),'ylo':Y.min(0),'yhi':Y.max(0),'di':di,'closed':closed,'b':b}
for k,b in bones.items():make(k,np.fromfile(B/f'{k}-rest.f32','<f4').reshape(-1,3),np.fromfile(B/f'{k}-faces.u32','<u4').reshape(-1,3),b)
for r in stat:
 k=r['id'];make(k,np.fromfile(T/f'{k}.f32','<f4').reshape(-1,3),np.fromfile(T/f'{k}.u32','<u4').reshape(-1,3),None)
def signed(X,b):
 lb=N(np.maximum(np.maximum(b['lo']-X,X-b['hi']),0));m=lb<=.1;d=lb.copy();d[m]=np.array([b['di'].EvaluateFunction(x) for x in X[m]]);return d
for k in raw:
 X=np.fromfile(L/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float)/S;V=np.fromfile(L/f'{k}-groupLift.f32','<f4').reshape(-1,3).astype(float)/S;parent=np.fromfile(A/f'{k}-parent.bin','<u4');w=np.fromfile(P/'reference'/f'{k}-weights.bin','<f4');pin=(w[parent]==0)|(w[parent]==1);powner=np.where(w[parent]==0,specs[k]['a'],np.where(w[parent]==1,specs[k]['b'],'free'));rows=[]
 for n,b in parts.items():
  if not b['closed'] or np.any(V.max(0)<b['ylo'])or np.any(b['yhi']<V.min(0)):continue
  x=signed(X,b);y=signed(inverse(V,b['b'])if b['b'] else V,b);bad=(y<-.1)&(y<x-.1);fixed=bad&pin;bad0=y<-.1;r={'bone':n,'posedInsideBeyond0p1':int(bad0.sum()),'newWorseBeyond0p1':int(bad.sum()),'pinnedNewWorse':int(fixed.sum()),'pinnedOtherOwner':int((fixed&(powner!=n)).sum()),'pinnedMaxDepthMm':float(-y[fixed].min())if fixed.any()else 0.,'maxDepthMm':float(max(0,-y.min())),'ids':np.flatnonzero(fixed).tolist(),'coarseGroups':np.unique(parent[fixed]).tolist()}
  if bad0.any():rows.append(r);print(k,n,{a:b for a,b in r.items()if a not in ('ids','coarseGroups')},flush=True)
 out.append({'muscle':k,'pinCount':int(pin.sum()),'rows':rows})
(O/'pinned-bone0830.json').write_text(json.dumps({'scope':__doc__,'closedBones':sum(v['closed']for v in parts.values()),'rows':out,'releaseReady':False},indent=2))
