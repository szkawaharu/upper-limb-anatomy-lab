"""Independent native BVH nearest + multi-ray oriented winding diagnostic.
Uses unchanged split source/actual mesh, no source reassignment. Tests
distance against VTK and records pseudonormal/parity differences rather
than treating them as cleared. No clinical or exact triangle claim."""
from pathlib import Path
import ctypes as C,numpy as np,time,json,sys,importlib.util
from numpy.ctypeslib import ndpointer as NP
lib=C.CDLL(str(Path('../grid1330/closed-distance1330.so').resolve()));A64=NP(dtype=np.float64,flags='C_CONTIGUOUS');U32=NP(dtype=np.uint32,flags='C_CONTIGUOUS');I32=NP(dtype=np.int32,flags='C_CONTIGUOUS');lib.build_mesh.argtypes=[A64,U32,C.c_uint32];lib.build_mesh.restype=C.c_void_p;lib.free_mesh.argtypes=[C.c_void_p];lib.free_mesh.restype=None;lib.query_mesh.argtypes=[C.c_void_p,A64,C.c_uint32,A64,U32,A64,I32,I32,C.c_int];lib.query_mesh.restype=None
class Mesh:
 def __init__(self,V,F):
  self.V=np.ascontiguousarray(V,dtype='<f8');self.F=np.ascontiguousarray(F,dtype='<u4');self.p=lib.build_mesh(self.V,self.F,len(F));assert self.p
 def close(self):
  if self.p:lib.free_mesh(self.p);self.p=None
 def __enter__(self):return self
 def __exit__(self,*a):self.close()
 def query(self,X,threads=3):
  X=np.ascontiguousarray(X,dtype='<f8');n=len(X);d=np.empty(n,'<f8');f=np.empty(n,'<u4');b=np.empty((n,3),'<f8');flag=np.empty(n,'<i4');w=np.empty(n,'<i4')
  lib.query_mesh(self.p,X,n,d,f,b,flag,w,threads)
  assert f.max(initial=0)<len(self.F) and np.all(np.isfinite(d))and np.all(np.isfinite(b))
  return d,f,b,flag,w
def cube():
 V=np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]],float)
 F=np.array([[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],[1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7]],'<u4')
 rng=np.random.default_rng(0);X=rng.uniform(-.5,1.5,(10000,3))
 outside=np.maximum(np.maximum(-X,X-1),0);inside=np.all(outside==0,axis=1);exact=np.linalg.norm(outside,axis=1);exact[inside]=-np.min(np.c_[X[inside],1-X[inside]],axis=1)
 with Mesh(V,F)as m:d,f,b,flag,w=m.query(X)
 assert np.max(np.abs(d-exact))<1e-12 and not np.any(flag)and np.array_equal(w,inside)
 c=np.einsum('ij,ijk->ik',b,V[F[f]]);assert np.max(np.abs(np.linalg.norm(X-c,axis=1)-np.abs(d)))<1e-12
 # Coherent cavity: negative nested shell subtracts winding, independent of
 # nearest normals. Two overlapping positive cubes produce winding2.
 with Mesh(np.r_[V,V*.5+.25],np.r_[F,F[:,::-1]+8])as m:d,f,b,fl,w=m.query(np.array([[.5,.5,.5],[.125,.5,.5],[-.1,.5,.5]]))
 assert np.array_equal(w,[0,1,0])and np.array_equal(np.sign(d),[1,-1,1])and not np.any(fl)
 with Mesh(np.r_[V,V+.2],np.r_[F,F+8])as m:d,f,b,fl,w=m.query(np.array([[.5,.5,.5],[.1,.1,.1],[-.1,.5,.5]]))
 assert np.array_equal(w,[2,1,0])and np.array_equal(np.sign(d),[-1,-1,1])and not np.any(fl)
 return {'cubePoints':10000,'nestedCavity':True,'overlappingPositiveShells':True,'maxErrorMm':float(np.max(np.abs(np.linalg.norm(X-c,axis=1)-np.abs(exact))))}
def loadwd():
 sp=importlib.util.spec_from_file_location('wd','research/20261231-1330/whole-depth1330.py');wd=importlib.util.module_from_spec(sp);sp.loader.exec_module(wd);return wd
if __name__=='__main__':
 wd=loadwd();print(cube(),flush=True);O=Path('../grid1300');L=Path('../grid1200');mode=sys.argv[1];t=time.time();N=[len(np.fromfile('/tmp/native-lat-field0200/sourceFloat32.bin','<f4'))//3,len(np.fromfile(O/'serratus/canonicalSourceMm.bin','<f8'))//3]
 roots=[L,O];k=[f'commoncoarsecover-{mode}-h12-p000-w5','serratus-canonical-chart-h12'];J=[f'joint-native-serratus-{mode}-h12-lat',f'joint-native-serratus-{mode}-h12-serratus'];names=[mode,'serratus'];X=[];F=[];Y=[];Z=[]
 for i in range(2):
  P=roots[i]/(k[i]+'-part');Q=roots[i]/(J[i]+'-part');name=names[i];X.append(np.fromfile(P/f'{name}-source-mm.bin','<f8').reshape(-1,3));F.append(np.fromfile(P/f'{name}-faces.bin','<u4').reshape(-1,3));Y.append(np.fromfile(P/f'{name}-decoded.bin','<f8').reshape(-1,3)/.00555);Z.append(np.fromfile(Q/f'{name}-decoded.bin','<f8').reshape(-1,3)/.00555)
 rows=[]
 for i in range(2):
  j=1-i;dAll=[];checks=[]
  for stage,V in zip(['source','initial','joint'],[X,Y,Z]):
   ts=time.time();A=V[i][:N[i]];S=wd.surf(V[j],F[j]);assert wd.vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(S[0]);
   with Mesh(V[j],F[j])as m:d,f,b,flag,w=m.query(A)
   nativeSec=time.time()-ts;dn,sel=wd.signed(S,A)
   q=sel[np.abs(d[sel])>.1];ids=np.unique(np.r_[q[::max(1,len(q)//300)],sel[np.argsort(d[sel])[:50]],np.flatnonzero((dn<-.1)!=(d<-.1))])
   ids=ids[np.abs(d[ids])>.1]
   pts=wd.vtk.vtkPolyData();p=wd.vtk.vtkPoints();p.SetData(wd.numpy_to_vtk(np.ascontiguousarray(A[ids]),deep=True));pts.SetPoints(p);enc=wd.vtk.vtkSelectEnclosedPoints();enc.SetInputData(pts);enc.SetSurfaceData(S[0]);enc.SetTolerance(1e-8);enc.Update();inside=wd.vtk_to_numpy(enc.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool)
   delta=np.abs(np.abs(d[sel])-np.abs(dn[sel]));wmis=ids[inside!=(d[ids]<0)];pseudomis=sel[((dn[sel]<0)!=(d[sel]<0))&(np.abs(d[sel])>.1)]
   verify=np.einsum('ij,ijk->ik',b,V[j][F[j][f]]);err=np.abs(np.linalg.norm(A-verify,axis=1)-np.abs(d));row={'stage':stage,'query':names[i],'nativeSeconds':nativeSec,'flagCounts':{str(int(v)):int((flag==v).sum())for v in np.unique(flag)},'windingCounts':{str(int(v)):int((w==v).sum())for v in np.unique(w)},'absoluteDistanceMaxDifferenceMm':float(delta.max(initial=0)),'closestWitnessMaxResidualMm':float(err.max(initial=0)),'pseudonormalSignDisagreementsOver0.1Mm':len(pseudomis),'pseudonormalMismatchWinding':{str(int(v)):int((w[pseudomis]==v).sum())for v in np.unique(w[pseudomis])},'enclosedCompared':len(ids),'enclosedWindingSignDisagreements':len(wmis),'enclosedMismatchExamples':[{'index':int(k),'distance':float(d[k]),'vtkImplicit':float(dn[k]),'winding':int(w[k]),'flag':int(flag[k])}for k in wmis[:10]]}
   checks.append(row);dAll.append(d);print(row,flush=True)
  a,b,c=dAll;rows.append({'query':names[i],'target':names[j],'checks':checks,'baseline':wd.describe(a,b),'joint':wd.describe(a,c),'newAdverse':int(((np.maximum(-c,0)-np.maximum(-a,0)>.1)&(np.maximum(-b,0)-np.maximum(-a,0)<=.1)).sum())})
  np.savez_compressed(f'../grid1330/native-depth-{mode}-{i}.npz',source=a,initial=b,joint=c)
 Path(f'../grid1330/native-depth-{mode}.json').write_text(json.dumps({'scope':__doc__,'mode':mode,'rows':rows,'seconds':time.time()-t,'releaseReady':False},indent=2))
