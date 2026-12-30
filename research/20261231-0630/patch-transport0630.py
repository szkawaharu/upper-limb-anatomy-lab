"""Directional transport of 135° stock-near surface correction using exact
original weights and sampled bone transforms. Tested at discrete measured
angles, not a continuous deformation certificate or adopted architecture."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from scipy.spatial.transform import Rotation
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0630/results');D=Path('work0330');S=.00555;N=lambda v:np.linalg.norm(v,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
k='v60DeltMid';X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4').astype(float);pin=(w==0)|(w==1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
stockq=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3);target=np.fromfile(O/f'{k}-patch17-micro-135.f32','<f4').reshape(-1,3);d=(target.astype(float)-stockq.astype(float))/S;assert np.all(d[pin]==0)
rig=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'))
def blend(a):
 b=next(x['bones']for x in rig['stockFrames']if x['angle']==a and x['yaw']==315);qa=np.array(b['scapula']['q']);qb=np.array(b['humerus']['q'])
 if qa@qb<0:qb=-qb
 q=qa*(1-w[:,None])+qb*w[:,None];q/=N(q)[:,None];return Rotation.from_quat(q)
local=blend(135).inv().apply(d)
def metric(v):
 e=N(v[E[:,1]]-v[E[:,0]])/L;a=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A
 return np.r_[e,a]
def smooth(t):t=np.clip(t,0,1);return t*t*t*(10+t*(-15+6*t))
rows=[]
for a in (0,30,60,90,135,171):
 root=R.parent if a>=135 else Path('/tmp/stock-trap0330');Q=np.fromfile(root/f'{k}-{a}.f32','<f4').reshape(-1,3);q=Q.astype(float)/S;g0=metric(q);bad0=(g0<.5)|(g0>2)
 # Smooth activation with exact zero at neutral; no angle snap/guard-specific masking.
 # Compare two predefined alternatives: gradual and a broad high-angle window.
 for name,amp in [('gradual',float(smooth(a/135))),('window',float(smooth((a-60)/75)*smooth((180-a)/45)))]:
  if a==135:V=target.copy()
  elif amp==0:V=Q.copy()
  else:V=((q+amp*blend(a).apply(local))*S).astype('<f4')
  V[pin]=Q[pin];assert np.array_equal(V[pin],Q[pin]);v=V.astype(float)/S;g=metric(v);bad=(g<.5)|(g>2);worse=np.maximum(np.minimum(.5,g0)-g,0)+np.maximum(g-np.maximum(2,g0),0)
  row={'angle':a,'mode':name,'amplitude':amp,'stockBad':int(bad0.sum()),'candidateBad':int(bad.sum()),'newShapeBad':int((bad&~bad0).sum()),'worseRatioCount':int((worse>1e-5).sum()),'maxWorseRatio':float(worse.max(initial=0)),'maxMoveMm':float(N(v-q).max()),'ownerExact':True,'sha':H(V.tobytes())}
  print(row,flush=True);V.tofile(O/f'{k}-patch-transfer-{name}-{a}.f32');rows.append(row)
(O/'patch-transport0630.json').write_text(json.dumps({'scope':__doc__,'sourceCandidateSHA':H(target.tobytes()),'rows':rows,'releaseReady':False},indent=2))
