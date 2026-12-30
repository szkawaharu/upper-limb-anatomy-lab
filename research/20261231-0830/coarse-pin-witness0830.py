"""Independent verification of impossible surface-only correction at original
coarse exact fixed vertices, not reliant on raw remapping. Closed-source
bone inside sign cross-check with VTK enclosed points + nearest cell search.
Rigid translations only require at least measured nearest-surface depth."""
from pathlib import Path
import numpy as np,json,vtk
from scipy.spatial.transform import Rotation as R
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray,vtk_to_numpy
S=.00555;P=Path('/tmp/gh-composite-stock0830');O=Path('work0830/results');B=Path('work0700/results/shoulder-rig-bones');rr=json.load(open(O/'composite-input0830.json'))['rows'][0];k='v60DeltAnt';X=np.fromfile(P/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(P/'reference'/f'{k}-weights.bin','<f4');ids=np.flatnonzero(w==0);X=X[ids];N=lambda q:np.linalg.norm(q,axis=-1);out=[]
def poly(V,F=None):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(V,deep=True));p.SetPoints(pts)
 if F is not None:
  cl=vtk.vtkCellArray();cl.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p.SetPolys(cl)
 return p
def query(p,loc,X):
 e=vtk.vtkSelectEnclosedPoints();e.SetInputData(poly(X));e.SetSurfaceData(p);e.SetTolerance(1e-9);e.CheckSurfaceOn();e.Update();m=vtk_to_numpy(e.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool)
 d=[];nearest=[]
 for x in X:
  q=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);dist=vtk.reference(0.);loc.FindClosestPoint(x,q,cell,sub,dist);v=float(dist)**.5;d.append(v);nearest.append([int(cell),q])
 return m,np.array(d),nearest
def tr(V,b):return R.from_quat(b['q']).apply(V-np.array(b['rest'])/S)+np.array(b['p'])/S
def iv(V,b):return R.from_quat(b['q']).inv().apply(V-np.array(b['p'])/S)+np.array(b['rest'])/S
for other in ['scapula','humerus']:
 f=np.fromfile(B/f'{other}-faces.u32','<u4').reshape(-1,3);v=np.fromfile(B/f'{other}-rest.f32','<f4').reshape(-1,3).astype(float)/S;p=poly(v,f);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(p)
 baseM,baseD,_=query(p,loc,X);baseSigned=np.where(baseM,-baseD,baseD)
 for mode,b in [('stock',rr['baseBones']),('fadeComposite',rr['bones'])]:
  tag='stock'if mode=='stock'else 'compositeSelected';q=np.fromfile(P/f'{k}-p90-a135-ax0-{tag}.f32','<f4').reshape(-1,3).astype(float)[ids]/S;ownerError=float(N(tr(X,b['clavicle'])-q).max());x=iv(q,b[other]);m,d,nearest=query(p,loc,x);signed=np.where(m,-d,d);bad=(signed<-.1)&(signed<baseSigned-.1);i=int(np.argmax(np.where(bad,d,0)));di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p);sd=float(di.EvaluateFunction(x[i]))
  row={'mode':mode,'otherBone':other,'originalCoarsePinCount':len(ids),'newWorsePinnedCount':int(bad.sum()),'insideCheck':bool(m[i]),'deepestPinID':int(ids[i]),'sourcePointMm':X[i].tolist(),'actualPinPointMm':q[i].tolist(),'otherBoneLocalPointMm':x[i].tolist(),'sourceSignedMm':float(baseSigned[i]),'depthToNearestSurfaceMm':float(d[i]),'implicitSignedDepthMm':sd,'independentDepthAbsErrorMm':float(abs(sd+d[i])),'closestSourceBoneTriangle':nearest[i][0],'closestSourceBonePointMm':nearest[i][1],'allPinsOwnerFitMm':ownerError,'minimumPureRelativeTranslationMm':float(d[i]),'ids':ids[bad].tolist()}
  out.append(row);print({k:v for k,v in row.items()if k!='ids'},flush=True)
(O/'coarse-pin-witness0830.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
