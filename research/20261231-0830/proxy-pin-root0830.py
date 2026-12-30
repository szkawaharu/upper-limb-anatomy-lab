"""Trace source of original heuristic 0/1 weights to landmark-proxy segments
and saturation; exact original source binding already verified independently.
No retuning or owner reassignment."""
from pathlib import Path
import numpy as np,json,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
S=.00555;P=Path('/tmp/gh-composite-stock0830');O=Path('work0830/results');A=O/'raw';B=Path('work0700/results/shoulder-rig-bones');N=lambda x:np.linalg.norm(x,axis=-1)
V={'v60DeltAnt':([[-105,-85,1344],[-140,-90,1344]],[[-213,-84,1199],[-218,-84,1188]],'clavicle'),'v60DeltMid':([[-145,-92,1357],[-163,-91,1357]],[[-215,-75,1193],[-220,-75,1188]],'scapula'),'v60DeltPost':([[-95,-57,1320],[-143,-67,1342]],[[-215,-60,1198],[-220,-63,1188]],'scapula')}
def world(p):
 x,y,z=np.array(p,float).T;return np.c_[-(x+14),1.70/S+z-1341,y+72+.08/S]
def seg(X,P):
 a,b=P;d=b-a;t=np.clip((X-a)@d/(d@d),0,1);return N(X-a-t[:,None]*d)
def loc(k):
 X=np.fromfile(B/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(B/f'{k}-faces.u32','<u4').reshape(-1,3);p=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(X,deep=True));p.SetPoints(pt);cl=vtk.vtkCellArray();cl.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p.SetPolys(cl);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p);return di
out=[]
for k,(p0,p1,owner) in V.items():
 X=np.fromfile(A/f'{k}-coarse64.bin','<f8').reshape(-1,3)/S;W=np.fromfile(P/'reference'/f'{k}-weights.bin','<f4');p0=world(p0);p1=world(p1);a=seg(X,p0);b=seg(X,p1);orig=np.clip((a/(a+b)-.10)/.80,0,1);orig=orig*orig*(3-2*orig);explicitA=(a<8)&(a<b*.7);explicitB=(b<8)&(b<a*.7);orig[explicitA]=0;orig[explicitB]=1
 rows=[]
 for n,owner0,seg0 in [(0,owner,p0),(1,'humerus',p1)]:
  di=loc(owner0);pts=np.linspace(seg0[0],seg0[1],101);d=np.array([di.EvaluateFunction(x)for x in pts]);ids=np.flatnonzero(W==n);pred=np.flatnonzero(orig==n)
  rows.append({'end':n,'owner':owner0,'actualFixed':len(ids),'originalProxyFixed':len(pred),'fixedIDExactMatch':np.array_equal(ids,pred),'actualOnly':np.setdiff1d(ids,pred).tolist(),'predictedOnly':np.setdiff1d(pred,ids).tolist(),'explicitWithin8':int((explicitA if n==0 else explicitB)[ids].sum()),'saturatedOnly':int((~(explicitA if n==0 else explicitB)[ids]).sum()),'distanceToProxyMaxMm':float((a if n==0 else b)[ids].max(initial=0)),'proxySignedBoneDistanceMmMin':float(d.min()),'proxySignedBoneDistanceMmMax':float(d.max()),'proxyEndpointsSignedBoneDistanceMm':d[[0,-1]].tolist()})
 print(k,rows,flush=True);out.append({'muscle':k,'rows':rows})
(O/'proxy-pin-root0830.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
