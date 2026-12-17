"""Recover one diagnostic upper trapezius return edge from the last surviving pinned seed."""
from pathlib import Path
from hashlib import sha256
import json,sys,os
import numpy as np, trimesh
from scipy.optimize import minimize
from local_tet_kernel import prepared
root=Path('../../midrange-audit/visual-local')
sys.path[:0]=[str(root),str(root/'test-results/pilot/reference/code-snapshot')]
from volumetric_reference import Solid
from material_pose import boundary_targets
H=lambda x:sha256(Path(x).read_bytes()).hexdigest()
read=lambda p:json.loads(Path(p).read_text())
cage=root/'test-results/pilot/reference/cage.npz'
assert H(cage)=='e42a0db7fb3613d57811af8825e56440053ce185ef61beaf99a3759fabfb8378'
with np.load(cage,allow_pickle=False) as z:
 R=z['sourcePoints']; T=z['tets']; C=z['classes'][:len(R)]; F=z['sourceFaces']; ctr=z['centerWorld']; scale=float(z['worldUnitsPerMm'])
mesh=trimesh.Trimesh(R,F,process=False)
assert mesh.is_watertight and mesh.is_winding_consistent
assert (len(R),len(F),len(T))==(23187,46402,80265)
free=C<0; fixed=np.flatnonzero(~free); assert len(fixed)==10616
m=Solid(R,T,fixed)
ed=lambda x:tuple(x[T[:,k]]-x[T[:,0]] for k in (1,2,3))
det=lambda a,b,c:np.einsum('ij,ij->i',a,np.cross(b,c))
D=det(*ed(R));assert D.min()>0
quality=lambda x:det(*ed(x))/D
cert=read('e24-plane64-candidate/independent/summary.json')
assert cert['allThreeGeometryChecksPassed'] and cert['plane']==64 and not cert['releaseEligible']
src=Path('e24-plane64-candidate/path.npz')
assert H(src)==cert['pathSha256']=='f5b8bdeebf504c80c914dea7f2d04f4df661ceb914e56c10681dcc1b155c70ed'
with np.load(src,allow_pickle=False) as z:
 np.testing.assert_array_equal(z['sourceFaces'],F)
 assert z['axes'][-1]==24
 x=z['nodes'][-1].copy()
assert sha256(x.astype('<f8').tobytes()).hexdigest()=='a070a6c274a71bc5de60912f73a7eb8fa18d9e13be79e1b17f275db99c7b185c'
rigPath=Path('e25-plane64-rig-preparation.json');rig=read(rigPath)
assert H(rigPath)=='c47d7a62840380dacbf399d9b4b04e190e73f4bf8de928c3cedae5a1b9cbb05c'
assert rig['fieldSignature']=='fnv1a32-6fa804f7' and rig['plane']==64
rows=[r for r in rig['rows'] if r['bone']=='clavicle' and 24<=r['lo']<r['hi']<=25]
angles=np.linspace(24,25,33)
assert [(z['lo'],z['hi']) for z in rows]==list(zip(angles[:-1],angles[1:]))
trunk=dict(q=[0,0,0,1],p=[0]*3,rest=[0]*3)
target=lambda b:boundary_targets(R,fixed,C,dict(a=trunk,b=b),ctr,scale)
bounds=(.95,1.05)
def enclose(B):
 margin=1e-10;n=0;lo=np.inf;hi=-np.inf
 pending=[(0,B)]
 while pending:
  d,W=pending.pop()
  L=W.min(axis=0)-margin;H=W.max(axis=0)+margin
  bad=(L<.95)|(H>1.05)
  if ((W[0]<.95+margin)|(W[-1]<.95+margin)|(W[0]>1.05-margin)|(W[-1]>1.05-margin)).any():
   return dict(passed=False,bounds=[float(L.min()),float(H.max())])
  if (~bad).any():lo=min(lo,float(L[~bad].min()));hi=max(hi,float(H[~bad].max()))
  if not bad.any():continue
  if d>=12:return dict(passed=False,bounds=[float(L.min()),float(H.max())])
  a,b,c,e=W[:,bad];f=(a+b)/2;g=(b+c)/2;h=(c+e)/2;i=(f+g)/2;j=(g+h)/2;k=(i+j)/2
  pending.extend([(d+1,np.array([a,f,i,k])),(d+1,np.array([k,j,h,e]))])
  n=max(n,d+1)
 return dict(passed=True,bounds=[lo,hi],depth=n)
def cert(x,y):
 u,v,w=ed(x);a,b,c=ed(y-x)
 f0=det(u,v,w)/D; f1=(det(a,v,w)+det(u,b,w)+det(u,v,c))/D
 f2=(det(a,b,w)+det(a,v,c)+det(u,b,c))/D
 f3=det(a,b,c)/D
 B=np.array([f0,f0+f1/3,f0+(2*f1+f2)/3,((f0+f1)+f2)+f3])
 assert np.max(np.abs(B[-1]-quality(y)))<1e-9
 return enclose(B)
def enforce(y,g,initial):
 q=quality(y);assert np.array_equal(y[fixed],g)
 if q.min()<.90 or q.max()>1.10:return None
 flagged=np.flatnonzero((q<.950025)|(q>1.049975))
 if not len(flagged):return y
 idx=np.unique(T[flagged]);idx=idx[free[idx]]
 for _ in range(2):
  hit=np.flatnonzero(np.isin(T,idx).any(1));idx=np.unique(T[hit]);idx=idx[free[idx]]
 hit=np.flatnonzero(np.isin(T,idx).any(1))
 fun=prepared(y,T[hit],D[hit],idx,lo=.950018,hi=1.049982,regularizer=4e-8)
 class Success(Exception):pass
 got=[]; counter=[0]
 def callback(v):
  counter[0]+=1
  if counter[0]%8:return
  z=y.copy();z[idx]+=v.reshape(-1,3)
  q=quality(z)
  if q.min()>=.950006 and q.max()<=1.049994:
   prove=cert(initial,z)
   if prove['passed']:
    got.append(z);raise Success
 try:
  fit=minimize(fun,np.zeros(3*len(idx)),jac=True,method='L-BFGS-B',bounds=[(-.12,.12)]*(3*len(idx)),callback=callback,
                options=dict(maxiter=1400,gtol=6e-13,ftol=1e-15,maxls=60,maxcor=24))
  z=y.copy();z[idx]+=fit.x.reshape(-1,3)
 except Success:z=got[0]
 assert np.array_equal(z[fixed],g)
 return z
out=Path('e25-plane64-candidate');out.mkdir(exist_ok=True)
np.testing.assert_array_equal(x[fixed],target(rows[0]['first']))
if '--source-only' in sys.argv:
 print('Verified exact plane-64 starting mesh, calibrated rig, and attachment identity. No solve launched.')
 sys.exit(0)
history=[x.copy()]; rec=[]
digest=lambda y:sha256(np.ascontiguousarray(y,dtype='<f8').tobytes()).hexdigest()
for j,row in enumerate(rows):
 assert np.array_equal(x[fixed],target(row['first']))
 goal=target(row['last']);parent=digest(x);f=out/f'knot-{j+1:02}.npz'
 if f.exists():
  with np.load(f,allow_pickle=False) as v:
   assert str(v['parent'])==parent and float(v['angle'])==row['hi']
   y=v['vertices']; tag=str(v['mode'])
 else:
  base=m.predict_boundary(x,goal); candidates=[('harmonic',base)]
  if j:
   for r in [1.,.5]:
    z=x+r*(x-history[-2])+(1-r)*(base-x);z[fixed]=goal
    candidates.append((f'transport-{r}',z))
  def excess(a):
   q=quality(a[1]);return float(np.sum(np.maximum(.95002-q,0)**2+np.maximum(q-1.04998,0)**2))
  candidates.sort(key=excess)
  for tag,seed in candidates:
   tri=enforce(seed,goal,x)
   if tri is None:continue
   b=cert(x,tri)
   if b['passed'] and np.array_equal(tri[fixed],goal):
    y=tri;break
   print('rejected attempt',row['hi'],tag, list(b['bounds']),flush=True)
  else:raise RuntimeError(f'No certified transport at {row["hi"]}; avoid adopting it')
  with f.with_suffix('.tmp').open('wb') as g:np.savez_compressed(g,parent=parent,angle=row['hi'],vertices=y,mode=tag)
  f.with_suffix('.tmp').replace(f)
 result=cert(x,y)
 assert result['passed'] and np.array_equal(y[fixed],goal)
 rec.append(dict(lo=row['lo'],hi=row['hi'],mode=tag,continuousVolumeEnclosure=result['bounds'],anchorCount=len(fixed),stateSha256=digest(y)))
 print(json.dumps(rec[-1]),flush=True)
 history.append(y);x=y
p=out/'path.npz'
with p.with_suffix('.tmp').open('wb') as g:np.savez_compressed(g,nodes=history,axes=angles,sourceFaces=F.astype('<u4'))
p.with_suffix('.tmp').replace(p)
summary=dict(scope='Candidate closed, exact continuous volume and fixed anchors on E24/P64 to E25/P64 only; no skeleton contact, surface, visuals or device acceptance.',inputSeedSha256=H(src),rigSha256=H(rigPath),pathSha256=H(p),records=rec,releaseEligible=False)
(out/'volume.json').write_text(json.dumps(summary,indent=2)+'\n')
