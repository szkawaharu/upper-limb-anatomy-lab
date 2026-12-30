"""Observed closed, consistently oriented historical trap: source-relative
signed-depth sample screen on every affected rhomboid vertex, edge midpoint
and face center. Not whole triangle signed-depth proof or tissue penetration
measurement. Nonmanifold stock neighbors excluded from signed-depth inference."""
from pathlib import Path
import numpy as np, json,hashlib,vtk,sys
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
D=Path('work0300');A=D/'payload';R=Path('/tmp/stock-trap0300');K='v58RhomboidMinor';S=.00555;F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);G=np.fromfile(R/'reference'/f'{K}-faces.bin','<u4').reshape(-1,3);Y0=np.fromfile(R/'reference'/f'{K}-rest.bin','<f4').reshape(-1,3).astype(float)/S
def topo(F):
 e=F[:,[0,1,1,2,2,0]].reshape(-1,2);u,ix,c=np.unique(np.sort(e,axis=1),return_inverse=True,return_counts=True,axis=0);orient=np.bincount(ix,weights=np.where(e[:,0]<e[:,1],1.,-1.))
 return dict(boundary=int((c==1).sum()),nonmanifold=int((c>2).sum()),orientationMismatch=int((orient!=0).sum()),edges=len(u))
def surf(V,F):
 poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V.astype(float),deep=True));poly.SetPoints(pt);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));poly.SetPolys(cells);sd=vtk.vtkImplicitPolyDataDistance();sd.SetInput(poly);return poly,sd
top=topo(F);assert not(top['boundary']or top['nonmanifold']or top['orientationMismatch'])
_,d0=surf(X,F);rows=[]
tag=sys.argv[1] if len(sys.argv)>1 else 'coupled-v4-rest-8';angles=[int(x)for x in sys.argv[2:]] if len(sys.argv)>2 else [30,60]
for a in angles:
 Q=np.fromfile(R/f'{K}-{a}.f32','<f4').reshape(-1,3).astype(float)/S;Y=np.fromfile(D/'results'/f'{tag}-{a}.f32','<f4').reshape(-1,3).astype(float)/S;V=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3).astype(float)/S;_,d=surf(V,F)
 m=np.any(Y!=Q,axis=1);e=np.unique(np.sort(G[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);ff=G[m[G].any(1)];ee=e[m[e].any(1)];idx=np.flatnonzero(m)
 sample=lambda z:np.concatenate((z[idx],z[ee].mean(1),z[ff].mean(1)))
 p0=sample(Y0);p=sample(Q);y=sample(Y);dep=lambda b,z:np.maximum(-np.array([b.EvaluateFunction(t)for t in z]),0)
 rest=dep(d0,p0);before=dep(d,p)-rest;after=dep(d,y)-rest;new=(before<=.1)&(after>.1);worse=(after>np.maximum(.1,before)+1e-6)
 res={'angle':a,'samples':len(p),'affectedVertices':len(idx),'affectedEdges':len(ee),'affectedFaces':len(ff),'sourceRestExtraOverPoint1Before':int((before>.1).sum()),'sourceRestExtraOverPoint1After':int((after>.1).sum()),'newAbovePoint1':int(new.sum()),'worseBeyondPoint1':int(worse.sum()),'totalDeficitBeforeMm':float(np.maximum(before-.1,0).sum()),'totalDeficitAfterMm':float(np.maximum(after-.1,0).sum()),'maxExtraBeforeMm':float(before.max(initial=0)),'maxExtraAfterMm':float(after.max(initial=0)),'maxWorseMm':float((after-before).max(initial=0)),'worseWitnessIDs':np.flatnonzero(worse).tolist(),'newWitnessIDs':np.flatnonzero(new).tolist()}
 rows.append(res);print(a,{k:v for k,v in res.items()if not k.endswith('IDs')},flush=True)
other={}
for k in ('v58RhomboidMinor','v58Levator','v59TrapMiddle'):
 other[k]=topo(np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3))
(D/'results'/('rhomb-trap-depth0300.json' if tag=='coupled-v4-rest-8' else f'{tag}-depth0300.json')).write_text(json.dumps({'scope':__doc__,'closedOrientedTrap':top,'stockOtherTopology':other,'rows':rows,'releaseReady':False},indent=2))
