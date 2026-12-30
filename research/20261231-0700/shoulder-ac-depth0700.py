"""Shoulder AC joint source-bound signed-depth diagnostic; measured rigid
poses, no clinical interpretation and no source/rig change."""
from pathlib import Path
import numpy as np,json,gzip,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
from scipy.spatial.transform import Rotation
D=Path('work0330');O=Path('work0700/results');R=O/'shoulder-rig-bones';S=.00555
rig=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'))
parts={}
for k in ('scapula','clavicle','humerus'):
 X=np.fromfile(R/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.u32','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)
 b=vtk.vtkPolyData();p=vtk.vtkPoints();p.SetData(numpy_to_vtk(X,deep=True));b.SetPoints(p);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));b.SetPolys(cells)
 ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0;assert closed,k
 di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b);samples=np.concatenate([X,X[E].mean(1),X[F].mean(1)]);parts[k]={'X':X,'F':F,'E':E,'samples':samples,'closed':closed,'di':di,'bbox':[X.min(0),X.max(0)]}
def depth(k,points):
 b=parts[k];lo,hi=b['bbox'];m=np.all((points>=lo)&(points<=hi),1);d=np.zeros(len(points));d[m]=np.maximum(-np.array([b['di'].EvaluateFunction(z)for z in points[m]]),0);return d
rows=[]
for a in (0,30,60,90,135,171):
 rr=next(r['bones']for r in rig['stockFrames']if r['angle']==a and r['yaw']==315)
 for k,l in [('scapula','clavicle'),('clavicle','scapula'),('scapula','humerus'),('humerus','scapula')]:
  p=parts[k];s=p['samples'];src=depth(l,s);bk,bl=rr[k],rr[l];rk=Rotation.from_quat(bk['q']);rl=Rotation.from_quat(bl['q']);posed=rk.apply(s-np.array(bk['rest'])/S)+np.array(bk['p'])/S;back=rl.inv().apply(posed-np.array(bl['p'])/S)+np.array(bl['rest'])/S;d=depth(l,back);delta=d-src;bad=delta>.1
  row={'angle':a,'surface':k,'obstacle':l,'sampleCount':len(s),'sourceInside':int((src>0).sum()),'posedInside':int((d>0).sum()),'sourceMaxMm':float(src.max(initial=0)),'posedMaxMm':float(d.max(initial=0)),'newRelativeDepthOver01Mm':int(bad.sum()),'maxExtraDepthMm':float(delta.max(initial=0)),'medianAdverseMm':float(np.median(delta[bad]))if bad.any()else 0.,'newIDs':np.flatnonzero(bad).tolist(),'maxPointWorldMm':posed[int(delta.argmax())].tolist()}
  rows.append(row);print(a,k,l,row['newRelativeDepthOver01Mm'],round(row['sourceMaxMm'],4),round(row['posedMaxMm'],4),round(row['maxExtraDepthMm'],4),flush=True)
(O/'shoulder-ac-depth0700.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
