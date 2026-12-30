"""Independent static source-relative neighbor signed samples using only
closed, consistently oriented source/historical/alternative trap as the
distance reference. Neighbor stock nonmanifold geometry is never used as
signed reference. All selected neighbor vertices, edges and face centers
screened with AABB cull. No whole triangle, temporal or clinical proof."""
from pathlib import Path
import numpy as np,json,sys,vtk,hashlib
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
D=Path('work0330');A=D/'payload';R=Path('/tmp/stock-trap0330');O=D/'results';S=.00555;a=int(sys.argv[1]);tag=sys.argv[2];F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);Q=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3).astype(float)/S;Y=np.fromfile(O/f'{tag}-{a}.f32','<f4').reshape(-1,3).astype(float)/S
def surf(V,F):
 poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V,deep=True));poly.SetPoints(pt);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));poly.SetPolys(cells);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly);return poly,di,V.min(0),V.max(0)
p0,d0,l0,h0=surf(X,F);p1,d1,l1,h1=surf(Q,F);p2,d2,l2,h2=surf(Y,F)
def depth(di,z,lo,hi):
 sel=((z>=lo)&(z<=hi)).all(1);o=np.zeros(len(z));o[sel]=np.maximum(-np.array([di.EvaluateFunction(v)for v in z[sel]]),0);return o
rows=[]
for k in ('v58RhomboidMajor','v58RhomboidMinor','v58Levator','v59TrapMiddle'):
 G=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);V0=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;V=np.fromfile(R/f'{k}-{a}.f32','<f4').reshape(-1,3).astype(float)/S
 E=np.unique(np.sort(G[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);sample=lambda v:np.concatenate([v,v[E].mean(1),v[G].mean(1)])
 rest=sample(V0);pose=sample(V);active=(((pose>=l1)&(pose<=h1)).all(1)|((pose>=l2)&(pose<=h2)).all(1));r=depth(d0,rest[active],l0,h0);before=depth(d1,pose[active],l1,h1)-r;after=depth(d2,pose[active],l2,h2)-r
 new=(before<=.1)&(after>.1);worse=after>np.maximum(.1,before)+1e-6;row={'muscle':k,'samples':len(rest),'active':int(active.sum()),'historicBad':int((before>.1).sum()),'candidateBad':int((after>.1).sum()),'newAbovePoint1':int(new.sum()),'worseBeyondPoint1':int(worse.sum()),'historicDeficitMm':float(np.maximum(before-.1,0).sum()),'candidateDeficitMm':float(np.maximum(after-.1,0).sum()),'historicMaxExtraMm':float(before.max(initial=0)),'candidateMaxExtraMm':float(after.max(initial=0))};rows.append(row);print(a,tag,row,flush=True)
(O/f'{tag}-{a}-signed-depth.json').write_text(json.dumps({'scope':__doc__,'angle':a,'tag':tag,'candidateSHA':hashlib.sha256((O/f'{tag}-{a}.f32').read_bytes()).hexdigest(),'rows':rows,'releaseReady':False},indent=2))
