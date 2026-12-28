"""Raw linear diagnostic: distinguish fixed anatomical groups vs movable bone penetration."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
D=P('recovery1229-0430/p53');R=json.load(open(D/'receipt.json'));W=P('recovery1229-0530');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
class Bone:
 def __init__(self,fn,rig):
  r=vtk.vtkSTLReader();r.SetFileName(str(AT/fn));r.Update();poly=vtk.vtkPolyData();poly.DeepCopy(r.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14),1.70/s+xyz[:,2]-1341,xyz[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pts);self.poly=poly;self.d=vtk.vtkImplicitPolyDataDistance();self.d.SetInput(poly);self.rot=Rotation.from_quat(rig['q']);self.p=np.array(rig['p'])/s;self.rest=np.array(rig['rest'])/s;self.lo=v.min(0);self.hi=v.max(0)
 def back(self,z):return self.rot.inv().apply(z-self.p)+self.rest
 def signed(self,z,pose=True,margin=0):
  Z=self.back(z)if pose else z;v=np.linalg.norm(np.maximum(np.maximum(self.lo-Z,Z-self.hi),0),axis=1);ix=np.flatnonzero(v<=margin)
  for i in ix:v[i]=self.d.EvaluateFunction(Z[i])
  return v
 def grad(self,z):
  Z=self.back(z);v=np.empty_like(Z)
  for i,a in enumerate(Z):g=[0.,0.,0.];self.d.EvaluateGradient(a,g);v[i]=g
  return self.rot.apply(v)
rows=[]
for e in [93,101]:
 pose=next(x for x in R['source']if x['elev']==e);r=next(x for x in pose['rows']if x['id']=='v60DeltPost');q=np.load(P('recovery1229-0500/link-candidates/v60DeltPost-link.npz'));X=q['positionsMm'];F=q['faces'].astype(int);idx=q['clusterIndices'];w=np.frombuffer((D/r['weights']['file']).read_bytes(),'<f4');pin=(w[idx]==0)|(w[idx]==1);Y=np.fromfile(W/'direct'/f'{e}-v60DeltPost-linear.f32','<f4').reshape(-1,3).astype(float)/s
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);pF=pin[F].all(1);pE=pin[E].all(1)
 row={'elev':e,'pins':int(pin.sum()),'fixedOrigins':int((w[idx]==0).sum()),'fixedInsertions':int((w[idx]==1).sum()),'fixedAllFaces':int(pF.sum()),'fixedEdges':int(pE.sum()),'bone':{}}
 for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
  b=Bone(fn,pose['meta']['bones'][k]);p0=np.maximum(-b.signed(X,False),0);p1=np.maximum(-b.signed(Y),0);d=p1-p0
  pf=np.maximum(-b.signed(Y[F[pF]].mean(1)),0)-np.maximum(-b.signed(X[F[pF]].mean(1),False),0);pe=np.maximum(-b.signed(Y[E[pE]].mean(1)),0)-np.maximum(-b.signed(X[E[pE]].mean(1),False),0)
  z={'verticesOver.1':int((d>.1).sum()),'maxAdditionalMm':float(d.max()),'fixedVerticesOver.1':int(((d>.1)&pin).sum()),'fixedMaxMm':float(d[pin].max()),'fixedFaceCentersOver.1':int((pf>.1).sum()),'fixedEdgeMidsOver.1':int((pe>.1).sum()),'topFreeVertices':np.argsort(-np.where(pin,-1e9,d))[:15].tolist()}
  row['bone'][k]=z
 print(row,flush=True);rows.append(row)
(W/'fixed-contact.json').write_text(json.dumps({'rows':rows,'releaseReady':False},indent=2))
