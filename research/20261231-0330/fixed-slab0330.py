"""One fixed source-space separating slab and divergence-free velocity law
for all actual sampled broad p90 rigid poses, no pose-specific weight changes.
Poisson/curl convex combinations are analytic div-free. Static artificial
flow integration; not actual continuous kinematics or clinical qualification."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from scipy.spatial.transform import Rotation
from scipy.spatial import ConvexHull
from scipy.optimize import minimize
D=Path('work0330');A=D/'payload';O=D/'results';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
# import geometry and analytic functions without running prior numerical sweep
src=(D/'volume-slab0330.py').read_text();exec(compile(src[:src.index("out={'scope'")],'geometry and slab fields','exec'))
rr=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));frames=[x for x in rr['stockFrames']if x['yaw']==315];actual={str(x['angle']):x['bones']for x in frames}
assert rr['rigComplete']and rr['stockComplete']and all(str(a)in actual for a in (0,30,60,90,135,171));for_angles=[0,30,60,90,135,171]
trails=[];pos={};reserve=0
for a in for_angles:
 b=actual[str(a)]['clavicle'];rot=Rotation.from_quat(b['q']);c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;omega=rot.as_rotvec();d=c1-c0
 z=np.concatenate([Rotation.from_rotvec(t*omega).apply(P-c0)+c0+t*d for t in np.linspace(0,1,129)])
 lips=(N(omega)*rad+N(d))/256+1e-4;reserve=max(reserve,lips);trails.append(z[ConvexHull(z).vertices]);pos[a]=(c1,omega,d,lips)
Z=np.concatenate(trails);Z=Z[ConvexHull(Z).vertices];B0=B[ConvexHull(B).vertices]
def gap(v):
 v=v/N(v);return float((Z@v).min()-(B0@v).max()-reserve)
opt=minimize(lambda v:-gap(v),u,method='Powell',options={'maxiter':100,'xtol':1e-9});axis=opt.x/N(opt.x);s0=float((B@axis).max()+.5);s1=float((Z@axis).min()-reserve-.5);assert s1>s0
print('FIXED',axis.tolist(),s0,s1,s1-s0,reserve,flush=True)
def blend_vf(Y,t,c1,omega,d,alpha):
 # exact convex combination of two divergence-free fields; weights not space varying.
 if alpha==0:return vf(Y,t,c1,omega,d,axis,s0,s1,'poisson')
 if alpha==1:return vf(Y,t,c1,omega,d,axis,s0,s1,'curl')
 return (1-alpha)*vf(Y,t,c1,omega,d,axis,s0,s1,'poisson')+alpha*vf(Y,t,c1,omega,d,axis,s0,s1,'curl')
def run(V,steps,args,start=0,end=1):
 Z=V.copy();h=(end-start)/steps
 for i in range(steps):
  t=start+i*h;k1=blend_vf(Z,t,*args);k2=blend_vf(Z+h*.5*k1,t+h*.5,*args);k3=blend_vf(Z+h*.5*k2,t+h*.5,*args);k4=blend_vf(Z+h*k3,t+h,*args);Z+=h*(k1+2*k2+2*k3+k4)/6
 return Z
out={'scope':__doc__,'fixedAxis':axis.tolist(),'fixedS0Mm':s0,'fixedS1Mm':s1,'transitionMm':s1-s0,'allBroadPathReserveMm':reserve,'actualRig':actual,'rows':[],'releaseReady':False}
for a in for_angles:
 c1,omega,d,_=pos[a]
 for alpha in (0.,.25,.5,.75,1.):
  V=run(X,12,(c1,omega,d,alpha));P32=(V*S).astype('<f4')
  b=actual[str(a)]['clavicle'];rigid=Rotation.from_quat(b['q']).apply(X[C==2]-np.array(b['rest'])/S)+np.array(b['p'])/S;err0=float(N(V[C==1]-X[C==1]).max());err2=float(N(V[C==2]-rigid).max())
  if a in (30,60):
   ref=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3);pinBefore=float(N(P32[C!=0].astype(float)-ref[C!=0].astype(float)).max()/S);P32[C!=0]=ref[C!=0]
  else:pinBefore=None;P32[C==1]=(X[C==1]*S).astype('<f4');P32[C==2]=(rigid*S).astype('<f4')
  f=O/f'fixedslab-{int(alpha*100)}-{a}.f32';P32.tofile(f);q={'angle':a,'alphaCurl':alpha,'steps':12,'trunkErrorMm':err0,'clavicleErrorMm':err2,'pinBeforeOverwriteMm':pinBefore,'metrics':metrics(P32.astype(float)/S),'sha':H(P32.tobytes()),'file':f.name};out['rows'].append(q);print(a,alpha,q['metrics'],flush=True)
(O/'fixed-slab0330.json').write_text(json.dumps(out,indent=2))
