"""Measured 135° geodesic source proximity patch with signed depth reserve. Reuse the two
approved exploratory research patch radii from the previous comparison;
never substitute a detached release-only shape for guarded sliding."""
from pathlib import Path
import numpy as np,json,vtk,os
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
class Guard:
 def __init__(self,m,c,ch,radius):
  self.m=m;self.ch=ch;g=m.g;self.ids0=ids0=g.ids[(g.grp[g.ids]==c)&(g.owners==1)];assert m.mode=='slide' and len(ids0)>0
  atlas=json.load(open('research/20261230-0330/atlas-receipt0330.json'));r=next(x for x in atlas['verified']if x['id']=='FMA13395')
  file=Path('/tmp/atlas0530/FMA13395.stl');assert g.H(file.read_bytes())==r['sha256']
  reader=vtk.vtkSTLReader();reader.SetFileName(str(file));reader.Update();poly=vtk.vtkPolyData();poly.DeepCopy(reader.GetOutput());sv=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);sv=np.c_[-(sv[:,0]+14),1.70/g.S+sv[:,2]-1341,sv[:,1]+72+.08/g.S]
  st=vtk_to_numpy(poly.GetPolys().GetConnectivityArray()).reshape(-1,3)
  def polydata(X,F):
   p0=vtk.vtkPolyData();pp=vtk.vtkPoints();pp.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));p0.SetPoints(pp);ca=vtk.vtkCellArray();ca.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p0.SetPolys(ca);return p0
  s0=polydata(sv,st);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(s0);loc.BuildLocator()
  near=[self.nearest(loc,x)for x in g.X[ids0]];self.sourceDist=sourceDist=np.array([x[2]for x in near]);sourceDi=vtk.vtkImplicitPolyDataDistance();sourceDi.SetInput(s0);self.sourceSigned=sourceSigned=np.array([sourceDi.EvaluateFunction(x)for x in g.X[ids0]])
  start=np.unique(st[np.array([x[1]for x in near])].ravel());E=np.unique(np.sort(st[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);w=np.linalg.norm(sv[E[:,1]]-sv[E[:,0]],axis=1);G=coo_matrix((np.r_[w,w],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(sv),len(sv))).tocsr();geod=dijkstra(G,directed=False,indices=start,min_only=True);keep=geod[st].min(1)<=radius;assert keep.any()
  posedSv=g.transform(sv,1,g.rigs[135]);full=polydata(posedSv,st);self.fullDi=vtk.vtkImplicitPolyDataDistance();self.fullDi.SetInput(full);self.tighten=float(os.environ.get('SLIDE_RESERVE_TIGHTEN','0'));assert 0<=self.tighten<=.02;self.signedTarget=-np.maximum(-sourceSigned,0)-(.08-self.tighten)
  patch=polydata(posedSv,st[keep]);self.lp=vtk.vtkStaticCellLocator();self.lp.SetDataSet(patch);self.lp.BuildLocator();self.pj,self.pw=g.weights(g.X[ids0],ch.lo,ch.n,m.h);self.target=sourceDist+.075-self.tighten
 @staticmethod
 def nearest(loc,x):
  v=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d0=vtk.reference(0.);loc.FindClosestPoint(x,v,cell,sub,d0);return np.array(v),int(cell),float(d0)**.5
 def sliding(self,Y):
  Z=np.einsum('ij,ijk->ik',self.pw,Y[self.pj]);near=[self.nearest(self.lp,x)for x in Z];N0=np.asarray([x[0]for x in near]);dist=np.asarray([x[2]for x in near]);signed=np.array([self.fullDi.EvaluateFunction(x)for x in Z]);return Z,N0,dist,signed
 def measure(self,Y):
  Z,ne,d,s=self.sliding(Y);bad=np.maximum(d-self.target,0);pen=np.maximum(self.signedTarget-s,0)
  return {'patchGapCount':int((bad>1e-4).sum()),'signedDepthCount':int((pen>1e-4).sum()),'maxPatchDistanceMm':float(d.max()),'maxAddedDepthMm':float((np.maximum(-s,0)-np.maximum(-self.sourceSigned,0)).max()),'severity':float(np.sum(bad*bad+pen*pen))}
 def objective(self,Y,w):
  Z,ne,dist,signed=self.sliding(Y);bad=np.maximum(dist-self.target,0);pen=np.maximum(self.signedTarget-signed,0);h=self.m.h
  fun=w*np.sum(bad*bad+pen*pen)/(h*h);gg=2*w*bad[:,None]*(Z-ne)/np.maximum(dist[:,None],1e-12)/(h*h)
  for j in np.flatnonzero(pen>0):
   grad=[0.,0.,0.];self.fullDi.EvaluateGradient(Z[j],grad);gg[j]-=2*w*pen[j]*np.asarray(grad)/(h*h)
  return float(fun),self.ch.scatter(self.pj,self.pw,gg)
