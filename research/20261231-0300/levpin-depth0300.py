"""Independent signed contact sample comparison of stock levator points
against closed source/historical/corrected trap. All original levator vertices,
edge midpoints and triangle centers. AABB pruning only when changed support
cannot become nearest or change inside/outside; numerical diagnostic, not
whole triangle or clinical measurement."""
from pathlib import Path
import numpy as np,json,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
D=Path('work0300');A=D/'payload';R=Path('/tmp/stock-trap0300');S=.00555;K='v58Levator';F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);Q=np.fromfile(A/'trap-30.f32','<f4').reshape(-1,3).astype(float)/S;Y=np.fromfile(D/'results/levpin-v4-rest-1.2-30.f32','<f4').reshape(-1,3).astype(float)/S;G=np.fromfile(R/'reference'/f'{K}-faces.bin','<u4').reshape(-1,3);U=np.fromfile(R/'reference'/f'{K}-rest.bin','<f4').reshape(-1,3).astype(float)/S;V=np.fromfile(R/f'{K}-30.f32','<f4').reshape(-1,3).astype(float)/S
def surf(V,F):
 poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V.astype(float),deep=True));poly.SetPoints(pt);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));poly.SetPolys(cells);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly);return poly,di
changed=np.any(Q!=Y,axis=1);ff=F[changed[F].any(1)];lo=np.minimum(Q[ff].min((0,1)),Y[ff].min((0,1)));hi=np.maximum(Q[ff].max((0,1)),Y[ff].max((0,1)));E=np.unique(np.sort(G[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);sample=lambda z:np.concatenate((z,z[E].mean(1),z[G].mean(1)));u=sample(U);v=sample(V)
_,d0=surf(X,F);_,d1=surf(Q,F);_,d2=surf(Y,F);baseD=np.array([d1.EvaluateFunction(p)for p in v]);dist=np.linalg.norm(np.maximum(np.maximum(lo-v,v-hi),0),axis=1);active=dist<=np.abs(baseD)+.0005
# Only changed triangles can change nearest distance; sign cannot change outside swept support.
ids=np.flatnonzero(active);yD=np.array([d2.EvaluateFunction(p)for p in v[ids]]);sD=np.array([d0.EvaluateFunction(p)for p in u[ids]]);rd=np.maximum(-sD,0);before=np.maximum(-baseD[ids],0)-rd;after=np.maximum(-yD,0)-rd;new=(before<=.1)&(after>.1);worse=after>np.maximum(.1,before)+1e-6
row={'scope':__doc__,'angle':30,'totalSamples':len(v),'explicitlyChangedSupportNear':len(ids),'prunedIdenticalNearest':int((~active).sum()),'sourceExtraOverPoint1BeforeNear':int((before>.1).sum()),'sourceExtraOverPoint1AfterNear':int((after>.1).sum()),'newAbovePoint1':int(new.sum()),'worseBeyondPoint1':int(worse.sum()),'sumDeficitBeforeNearMm':float(np.maximum(before-.1,0).sum()),'sumDeficitAfterNearMm':float(np.maximum(after-.1,0).sum()),'maxWorseMm':float((after-before).max(initial=0)),'worseWitnessIDs':ids[worse].tolist(),'releaseReady':False};(D/'results/levpin-depth0300.json').write_text(json.dumps(row,indent=2));print({k:v for k,v in row.items()if not k.endswith('IDs')})
