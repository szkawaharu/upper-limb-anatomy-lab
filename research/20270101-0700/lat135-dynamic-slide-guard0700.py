"""Use the same original uncertain scapular point IDs, geodesic patch
radii and signed penetration reserve as prior guarded sliding, evaluate
in source scapular coordinates by inverse artificial rigid stage
transform. No exact scapular target is enforced in sliding mode.
Optimizer intermediate fractions are numerical scaffolding, NOT poses."""
from pathlib import Path
import numpy as np,json,vtk
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
class DynamicGuard:
 def __init__(self,g,ids,h,lo,n,radius):
  self.g=g;self.h=h;self.ids=ids
  assert len(ids)>0 and np.all(np.isin(ids,g.ids[g.owners==1]))
  a=json.load(open('research/20261231-0330/atlas-receipt0330.json'));r=next(x for x in a['verified']if x['id']=='FMA13395');f=Path('/tmp/atlas0530/FMA13395.stl');assert g.H(f.read_bytes())==r['sha256']
  reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();poly=reader.GetOutput();sv=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);sv=np.c_[-(sv[:,0]+14),1.70/g.S+sv[:,2]-1341,sv[:,1]+72+.08/g.S];st=vtk_to_numpy(poly.GetPolys().GetConnectivityArray()).reshape(-1,3)
  def polydata(F):
   q=vtk.vtkPolyData();pp=vtk.vtkPoints();pp.SetData(numpy_to_vtk(np.ascontiguousarray(sv),deep=True));q.SetPoints(pp);ca=vtk.vtkCellArray();ca.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));q.SetPolys(ca);return q
  self.full=polydata(st);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(self.full);loc.BuildLocator();self.di=vtk.vtkImplicitPolyDataDistance();self.di.SetInput(self.full)
  near=[self.near(loc,x)for x in g.X[ids]];sd=np.array([x[2]for x in near]);ss=np.array([self.di.EvaluateFunction(x)for x in g.X[ids]])
  start=np.unique(st[np.array([x[1]for x in near])].ravel());E=np.unique(np.sort(st[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);w=np.linalg.norm(sv[E[:,1]]-sv[E[:,0]],axis=1);G=coo_matrix((np.r_[w,w],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(sv),len(sv))).tocsr()
  geod=dijkstra(G,directed=False,indices=start,min_only=True);keep=geod[st].min(1)<=radius;assert keep.any()
  self.patch=polydata(st[keep]);self.lp=vtk.vtkStaticCellLocator();self.lp.SetDataSet(self.patch);self.lp.BuildLocator();self.target=sd+.075-.005;self.signedTarget=-np.maximum(-ss,0)-(.08-.005);self.ss=ss
  self.pj,self.pw=g.weights(g.X[ids],lo,n,h);rig=g.rigs[135]['scapula'];self.rv=Rotation.from_quat(rig['q']).as_rotvec();self.a=np.array(rig['rest'])/g.S;self.b=np.array(rig['p'])/g.S
 @staticmethod
 def near(loc,x):
  v=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d=vtk.reference(0.);loc.FindClosestPoint(x,v,cell,sub,d);return np.array(v),int(cell),float(d)**.5
 def evaluate(self,Y,t,withgrad=False):
  P=np.einsum('ij,ijk->ik',self.pw,Y[self.pj]);rot=Rotation.from_rotvec(self.rv*t);Z=rot.inv().apply(P-self.a-t*(self.b-self.a))+self.a
  results=[self.near(self.lp,x)for x in Z];N0=np.array([x[0]for x in results]);dist=np.array([x[2]for x in results]);signed=np.array([self.di.EvaluateFunction(x)for x in Z]);bad=np.maximum(dist-self.target,0);pen=np.maximum(self.signedTarget-signed,0)
  q=dict(patchGapCount=int((bad>1e-4).sum()),signedDepthCount=int((pen>1e-4).sum()),maxPatchDistanceMm=float(dist.max()),maxAddedDepthMm=float((np.maximum(-signed,0)-np.maximum(-self.ss,0)).max()),severity=float(np.sum(bad*bad+pen*pen)))
  if not withgrad:return q
  G0=2*bad[:,None]*(Z-N0)/np.maximum(dist[:,None],1e-12)
  for j in np.flatnonzero(pen>0):
   grad=[0.,0.,0.];self.di.EvaluateGradient(Z[j],grad);G0[j]-=2*pen[j]*np.array(grad)
  GP=rot.apply(G0);val=self.pw[:,:,None]*GP[:,None,:];G=np.stack([np.bincount(self.pj.ravel(),weights=val[:,:,k].ravel(),minlength=len(Y))for k in range(3)],1)
  return q,G
