"""Fresh-homotopy source-relative forward bone clearance guard.
No rejected field is used as a seed. Prior exact candidate sample failures
select source witnesses only. Query original closed bone in inverse
artificial pose coordinates, preserve original penetration reserve,
tighten .1 mm diagnostic threshold internally to .085. No reciprocal or
full geometry clearance claim."""
from pathlib import Path
import importlib.util,numpy as np,json,vtk,os
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
class BoneGuard:
 def __init__(self,g,lo,n,h):
  self.g=g;self.h=h;self.n=n;self.rows=[];group=int(os.environ.get('QA_BONE_GROUP','8'));path='../grid0700/g8-forward-guard-witness0700.json'if group==8 else '../grid0700/g7-original-forward-guard-witness0700.json';r=json.load(open(path));assert r['angle']==135 and r['group']==group
  nds=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(nds);nds.loader.exec_module(nd)
  for row in r['rows']:
   path=Path('/tmp/atlas0530')/(row['atlasID']+'.stl');assert g.H(path.read_bytes())==row['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(path));reader.Update();o=reader.GetOutput();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
   v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/g.S+v[:,2]-1341,v[:,1]+72+.08/g.S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4')
   src=np.array([q['source']for q in row['rows']]);mesh=nd.Mesh(V,F);sd,_,_,fl,_=mesh.query(src,threads=1);assert np.max(abs(sd-np.array([q['sourceSigned']for q in row['rows']])))<1e-8;assert not np.any((fl!=0)&(abs(sd)>1e-6))
   pj,pw=g.weights(src,lo,n,h);r0=g.rigs[135].get(row['bone']);rv=Rotation.from_quat(r0['q']).as_rotvec()if r0 else np.zeros(3);a=np.array(r0['rest'])/g.S if r0 else np.zeros(3);b=np.array(r0['p'])/g.S if r0 else np.zeros(3)
   self.rows.append(dict(bone=row['bone'],mesh=mesh,pj=pj,pw=pw,rv=rv,a=a,b=b,target=-np.maximum(-sd,0)-.085,sourceReserve=np.maximum(-sd,0)))
 def evaluate(self,Y,t,withgrad=False):
  G=np.zeros_like(Y);severity=0.;count=0;uncertain=0;stats={}
  for r in self.rows:
   pj,pw=r['pj'],r['pw'];P=np.einsum('ij,ijk->ik',pw,Y[pj]);rot=Rotation.from_rotvec(r['rv']*t);Z=rot.inv().apply(P-r['a']-t*(r['b']-r['a']))+r['a']
   M=r['mesh'];d,fi,bc,fl,_=M.query(Z,threads=1);bad=np.maximum(r['target']-d,0);unc=(fl!=0)&(abs(d)>1e-6);u=int(unc.sum());b=int((bad>1e-4).sum());s=float(bad@bad);stats[r['bone']]=dict(points=len(d),violations=b,uncertain=u,maxAddedDepthMm=float((np.maximum(-d,0)-r['sourceReserve']).max(initial=0)),severity=s);severity+=s;count+=b;uncertain+=u
   if withgrad:
    near=np.einsum('ij,ijk->ik',bc,M.V[M.F[fi]]);diff=Z-near;norm=np.linalg.norm(diff,axis=1);grad=-2*bad[:,None]*np.sign(d)[:,None]*diff/np.maximum(norm[:,None],1e-12);GP=rot.apply(grad);val=pw[:,:,None]*GP[:,None,:]
    G+=np.stack([np.bincount(pj.ravel(),weights=val[:,:,k].ravel(),minlength=len(Y))for k in range(3)],1)
  out=dict(violations=count,uncertain=uncertain,severity=severity,rows=stats)
  return (out,G)if withgrad else out
