"""Repair three floating-point-sized sampled humerus adverse deltas with
strict original shape gates; independent full 82-bone and exact face contact
audits required afterward. No claim of correction of preexisting penetration."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0630/results');D=Path('work0330');S=.00555;N=lambda v:np.linalg.norm(v,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
X=np.fromfile(R/'v60DeltMid-rest.bin','<f4').reshape(-1,3).astype(float)/S;Q=np.fromfile(R.parent/'v60DeltMid-135.f32','<f4').reshape(-1,3).astype(float)/S;Y=np.fromfile(O/'v60DeltMid-patch17-135.f32','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/'v60DeltMid-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/'v60DeltMid-weights.bin','<f4');P=(w==0)|(w==1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
def shape(V):
 er=N(V[E[:,1]]-V[E[:,0]])/L;ar=N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/A
 return np.r_[er,ar]
g0=shape(Q);lo=np.minimum(.5,g0);hi=np.maximum(2,g0);bad0=(g0<.5)|(g0>2)
def q32(V):return (V*S).astype('<f4').astype(float)/S
def shapeCheck(V):
 g=shape(V);new=((g<.5)|(g>2))&~bad0;delta=np.maximum(lo-g,0)+np.maximum(g-hi,0)
 return bool(not np.any(new) and delta.max(initial=0)<=1e-5),float(delta.max(initial=0)),int(((g<.5)|(g>2)).sum())
# all samples and exact bone transform as previous independent check
sid=np.concatenate([np.repeat(np.arange(len(X))[:,None],3,1),np.c_[E,E[:,0]],F]);sb=np.concatenate([np.tile([1.,0.,0.],(len(X),1)),np.tile([.5,.5,0.],(len(E),1)),np.full((len(F),3),1/3)])
rigs=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(z['bones']['humerus'] for z in rigs['stockFrames'] if z['angle']==135 and z['yaw']==315);rot=Rotation.from_quat(rig['q']);off=np.array(rig['p'])/S;rest=np.array(rig['rest'])/S
fn=Path('/tmp/atlas0530/FMA23130.stl');atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);assert H(fn.read_bytes())==next(x['sha256']for x in atlas['verified']if x['id']=='FMA23130')
r=vtk.vtkSTLReader();r.SetFileName(str(fn));r.Update();b=r.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b)
def pts(V,ids):return np.sum(V[sid[ids]]*sb[ids,:,None],1)
def dep(V,ids,source=False):
 p=pts(V,ids)
 if not source:p=rot.inv().apply(p-off)+rest
 return np.maximum(-np.array([di.EvaluateFunction(z)for z in p]),0)
affected=np.array([25584,25586,46927]);vs=np.unique(sid[affected]);sel=np.flatnonzero(np.isin(sid,vs).any(1));src=dep(X,sel,True);base=dep(Q,sel)-src;limits=np.maximum(.1,base)
def local_check(V):
 d=dep(V,sel)-src;delta=d-limits
 return int((delta>1e-6).sum()),float(delta.max(initial=0)),[(int(i),float(x))for i,x in zip(sel,delta)if x>1e-6]
print('BASE',shapeCheck(Y),local_check(Y),'affected',vs)
# Revert one nearly unmoved vertex, otherwise nudge away from humerus in Float32 increments.
trials=[]
for revert in (False,True):
 for directionSign in (1,):
  T=Y.copy()
  if revert:T[5394]=Q[5394]
  # Compute exact world normal at sample 46927. Try nudge all three or subset.
  pp=rot.inv().apply(pts(T,[46927])[0]-off)+rest;g=[0.,0.,0.];di.EvaluateGradient(pp,g);g=rot.apply(np.array(g));g/=N(g)
  p2=rot.inv().apply(pts(T,[25584])[0]-off)+rest;g2=[0.,0.,0.];di.EvaluateGradient(p2,g2);g2=rot.apply(np.array(g2));g2/=N(g2)
  for m in (1,2,4,8,16,32):
   for group in ([4964],[4961],[5378],[4964,4961],[4964,5378],[4961,5378],[4964,4961,5378]):
    Z=T.copy();Z[group]+=m*1e-5*g
    if not revert:Z[5394]+=m*1e-5*g2
    Z=q32(Z);ok,shapeDelta,n=shapeCheck(Z)
    if not ok:continue
    bc,delta,ids=local_check(Z)
    if bc:continue
    if not np.array_equal(Z[P],Q[P]):continue
    change=float(N(Z-Y).max());trials.append((change,shapeDelta,n,group,revert,m,Z))
print('TRIALS',len(trials),flush=True)
if trials:
 change,sd,n,group,rev,m,Z=min(trials,key=lambda q:(q[0],q[1],q[2]));out=(Z*S).astype('<f4');out.tofile(O/'v60DeltMid-patch17-micro-135.f32');print('CHOSEN',change,sd,n,group,rev,m,local_check(Z))
 j={'scope':__doc__,'oldSHA':H((Y*S).astype('<f4').tobytes()),'newSHA':H(out.tobytes()),'microMaxMoveMm':change,'shapeMaxExtraRatio':sd,'shapeBad':n,'affectedSampleIDs':affected.tolist(),'sampleCount':len(sel),'boneLocalCheck':local_check(Z),'group':group,'revert5394':rev,'nudge':m,'releaseReady':False}
 (O/'patch17-micro0630.json').write_text(json.dumps(j,indent=2))
else:print('NONE_ACCEPTABLE')
