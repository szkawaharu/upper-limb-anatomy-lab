"""Source-based AC joint surface and relative rotation diagnostic; exact existing source pivot retained. No clinical validation."""
import numpy as np, vtk, json,gzip, time
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray,vtk_to_numpy
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation as R
from pathlib import Path
P=Path('work0700/results/shoulder-rig-bones');O=Path('work0730/results'); S=.00555
rr=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz')); rows={r['angle']:r['bones']for r in rr['stockFrames']if r['yaw']==315}
ac=np.array(rows[0]['scapula']['rest'])/S
def part(k):
 X=np.fromfile(P/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float)/S-ac; F=np.fromfile(P/f'{k}-faces.u32','<u4').reshape(-1,3)
 E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)
 b=vtk.vtkPolyData(); p=vtk.vtkPoints();p.SetData(numpy_to_vtk(X,deep=True));b.SetPoints(p);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));b.SetPolys(cells);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b)
 return X,F,E,b,di
def samples(X,F,E):return np.concatenate([X,X[E].mean(1),X[F].mean(1)])
def dist(di,X):return np.array([di.EvaluateFunction(v)for v in X])
def rel(q):
 return R.from_quat(q['clavicle']['q']).inv()*R.from_quat(q['scapula']['q'])
def main():
 pcs={k:part(k)for k in ['scapula','clavicle','humerus']}
 out={}
 for k,l in [('scapula','clavicle'),('clavicle','scapula')]:
  X,F,E,b,di=pcs[k]; Y,G,Q,_,dj=pcs[l]
  x=X[np.linalg.norm(X,axis=1)<24]
  d=dist(dj,x); sel=(d<2)&(d>-.5); p=x[sel]
  # counterpart closest points from exact surface query and positive clearance seam.
  near=[]; normals=[]
  for v in p:
   cp=[0.,0.,0.];dj.EvaluateFunctionAndGetClosestPoint(v,cp);near.append(cp)
   g=[0.,0.,0.];dj.EvaluateGradient(v,g);normals.append(g)
  near=np.array(near);normals=np.array(normals)
  midpoint=(p+near)/2;z=midpoint-midpoint.mean(0);_,s,V=np.linalg.svd(z,full_matrices=False)
  out[k]={'n':len(p),'centroid':p.mean(0).tolist(),'counterpartCentroid':near.mean(0).tolist(),'midpointCentroid':midpoint.mean(0).tolist(),'planeAxes':V.tolist(),'spreadMm':(s/np.sqrt(len(p))).tolist(),'meanNormal':normals.mean(0).tolist(),'distanceRange':[float(d[sel].min()),float(d[sel].max())]}
  np.savez_compressed(O/f'ac-patch-{k}.npz',p=p,other=near,normal=normals,midpoint=midpoint)
  print(k,out[k],flush=True)
 (O/'ac-patch0730.json').write_text(json.dumps(out,indent=2))
 for k in ['scapula','clavicle']:
  X,F,E,b,di=pcs[k]; # smooth approximation exclusively for candidate optimizer; independent exact checks later.
  size=30;h=.5;n=int(2*size/h+1)
  v=vtk.vtkSampleFunction();v.SetImplicitFunction(di);v.SetSampleDimensions(n,n,n);v.SetModelBounds(-size,size,-size,size,-size,size);v.ComputeNormalsOff();v.SetOutputScalarTypeToFloat();t=time.time();v.Update();f=vtk_to_numpy(v.GetOutput().GetPointData().GetScalars()).reshape(n,n,n).transpose(2,1,0).copy();np.savez_compressed(O/f'ac-sdf-{k}.npz',sdf=f,lo=-size,h=h);print(k,'grid',f.shape,'seconds',time.time()-t,flush=True)
if __name__=='__main__':main()
