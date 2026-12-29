"""Complete original fixed surface support, with exact BVH distance and VTK cross-check."""
from pathlib import Path
import ctypes,numpy as np
from scipy.spatial import cKDTree
L=ctypes.CDLL(str(Path(__file__).with_name('fixed_support_bvh1130.so')))
D=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS");I=np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
L.support_create.argtypes=[D,I,ctypes.c_int];L.support_create.restype=ctypes.c_void_p
L.support_query.argtypes=[ctypes.c_void_p,D,ctypes.c_int,D];L.support_query.restype=None
L.support_free.argtypes=[ctypes.c_void_p]
def edges(F):return np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def support_primitives(sets,flag):
 blocks=[];kinds=[];samples=[];stats=[]
 for z in sets:
  V=z['V'];F=z['F'];p=z[flag];F0=F[p[F].all(1)];E=edges(F);E0=E[p[E].all(1)]
  ef=edges(F0)if len(F0)else np.empty((0,2),int);efset=set(map(tuple,ef.tolist()))
  standaloneE=np.asarray([e for e in E0 if tuple(e) not in efset],int).reshape(-1,2)
  covered=np.unique(np.r_[F0.ravel(),E0.ravel()]);standaloneV=np.setdiff1d(np.flatnonzero(p),covered)
  for a,k in [(V[F0],3),(V[standaloneE][:,[0,1,1]],2),(np.broadcast_to(V[standaloneV,None],(len(standaloneV),3,3)),1)]:
   if len(a):blocks.append(a);kinds.append(np.full(len(a),k,int))
  stats.append({'fixedVertices':int(p.sum()),'fixedEdges':len(E0),'fixedFaces':len(F0),'isolatedEdges':len(standaloneE),'isolatedVertices':len(standaloneV)})
  samples.append({'points':V[p], 'edgeMid':V[E0].mean(1),'faceCentroid':V[F0].mean(1)})
 P=np.concatenate(blocks);K=np.concatenate(kinds)
 # Coordinate order-independent exact dedup across raw/common meshes.
 order=np.lexsort((P[:,:,2],P[:,:,1],P[:,:,0]),axis=1)
 S=np.take_along_axis(P,order[:,:,None],axis=1)
 key=np.c_[K,S.reshape(-1,9)];u,ix=np.unique(key,axis=0,return_index=True)
 return P[ix],K[ix],stats,samples
class Support:
 def __init__(self,P,K):
  self.P=np.ascontiguousarray(P,np.float64);self.K=np.ascontiguousarray(K,np.int32);assert len(P)>0 and np.isfinite(P).all()
  self.ptr=L.support_create(self.P,self.K,len(P));assert self.ptr
 def query(self,x):
  x=np.ascontiguousarray(x,np.float64).reshape(-1,3);r=np.empty(len(x),np.float64)
  L.support_query(self.ptr,x,len(x),r);return r
 def close(self):
  if self.ptr:L.support_free(self.ptr);self.ptr=None
 def vtk_check(self,pts):
  import vtk
  from vtk.util.numpy_support import numpy_to_vtk
  P=vtk.vtkPoints();P.SetData(numpy_to_vtk(np.ascontiguousarray(self.P.reshape(-1,3)),deep=True));v=vtk.vtkCellArray();e=vtk.vtkCellArray();f=vtk.vtkCellArray()
  for i,k in enumerate(self.K):
   a={1:v,2:e,3:f}[int(k)];a.InsertNextCell(int(k))
   for j in range(k):a.InsertCellPoint(i*3+j)
  poly=vtk.vtkPolyData();poly.SetPoints(P);poly.SetVerts(v);poly.SetLines(e);poly.SetPolys(f)
  loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly);loc.BuildLocator()
  r=[]
  for x in pts:
   q=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);d=vtk.reference(0.);loc.FindClosestPoint(x,q,ci,si,d);r.append(float(d)**.5)
  r=np.asarray(r);d=self.query(pts);return {'samples':len(pts),'maxErrorMm':float(abs(r-d).max()),'rmsErrorMm':float(np.sqrt(np.mean((r-d)**2)))}
