"""Refresh closest-surface signed tangent constraints at current diagnostic
iterate for the sampled original source point/bone witnesses. Exact source
depth reserve remains unchanged. This is local optimization, not clearance."""
from pathlib import Path
import json,re,numpy as np,vtk
from scipy.spatial.transform import Rotation as R
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
class DynamicBones:
 def __init__(self,m):
  self.m=m;self.g=m.g;g=m.g;self.rows=[];X=g.X;S=g.S;pose=g.rigs[90];self.pose=pose
  atlas=json.load(open('research/20261230-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']}
  html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
  for name in np.unique(m.planes['bone']):
   k=np.flatnonzero(m.planes['bone']==name);fn=bones[name];path=Path('/tmp/atlas0530')/fn;assert g.H(path.read_bytes())==idx[fn[:-4]]['sha256']
   rd=vtk.vtkSTLReader();rd.SetFileName(str(path));rd.Update();poly=vtk.vtkPolyData();poly.DeepCopy(rd.GetOutput())
   v=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));poly.SetPoints(pts);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly)
   di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly);d0=np.maximum(-self.signed(di,X[m.pi[k]]),0)
   target=-d0-.08
   if name in pose:
    rr=pose[name];rot=R.from_quat(rr['q']);p=np.asarray(rr['p'])/S;rest=np.asarray(rr['rest'])/S
   else:rot=R.identity();p=rest=np.zeros(3)
   self.rows.append((name,k,di,poly,rot,p,rest,target))
 @staticmethod
 def signed(di,x):
  a=vtk.vtkDoubleArray();a.SetNumberOfTuples(len(x));di.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(x),deep=False),a);return vtk_to_numpy(a).copy()
 def points(self,Y):
  m=self.m;P0=m.g.X[m.pi].copy()
  for c,ch in m.charts.items():
   _,_,_,t,pj,pw=m.maps[c];P0[t]=np.einsum('ij,ijk->ik',pw,Y[c][pj])
  return P0
 def refresh(self,Y,update=True):
  P0=self.points(Y);m=self.m;dp=np.zeros(len(P0));pn=m.pn.copy();pr=m.pr.copy()
  for name,k,di,poly,rot,p,rest,target in self.rows:
   x=rot.inv().apply(P0[k]-p)+rest;sd=self.signed(di,x);dp[k]=np.maximum(target-sd,0)
   if update:
    # Only active or near-threshold constraints are refreshed; distant
    # vertices have a zero local loss at current iterate.
    grad=np.zeros_like(x)
    for j,z in enumerate(x):
     if sd[j]>target[j]+.35:continue
     v=[0.,0.,0.];di.EvaluateGradient(z,v);grad[j]=v
    norm=np.linalg.norm(grad,axis=1);sel=norm>1e-8;ns=rot.apply(grad[sel]/norm[sel,None]);pn[k[sel]]=ns;pr[k[sel]]=np.einsum('ij,ij->i',ns,P0[k[sel]])+(target[sel]-sd[sel])/norm[sel]
    # Do not use a stale distant plane as a false active restriction.
    far=~sel;pr[k[far]]=np.einsum('ij,ij->i',pn[k[far]],P0[k[far]])-np.maximum(sd[far]-target[far],.35)
  if update:m.pn=pn;m.pr=pr
  return {'actualWitnessDepthDeficits':int((dp>.02).sum()),'actualWitnessMaxDepthReserveMm':float(dp.max(initial=0)),'actualWitnessDepthSeverity':float(np.dot(dp,dp))}
