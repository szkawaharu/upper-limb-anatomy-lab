"""Time-adaptive source separating slabs, positive smooth owner support
bounds, alternative C2 near-uniform gradient, analytic divergence-free Poisson velocity. Static artificial flow
parameterization; all original owner trajectories preserved, no clinical
or actual continuous-angle guarantee."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from scipy.spatial.transform import Rotation
from scipy.special import logsumexp
D=Path('work0330');A=D/'payload';O=D/'results';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
src=(D/'volume-slab0330.py').read_text();exec(compile(src[:src.index("out={'scope'")],'geometry and slab fields','exec'))
broad=json.load(open(O/'fixed-slab0330.json'));actual=broad['actualRig'];axis0=np.array(broad['fixedAxis']);b0=B.mean(0);freeC=X[C==0].mean(0)
tau=.15
def make_params(angle,axisMode,gaugeMode,t):
 b=actual[str(angle)]['clavicle'];rot=Rotation.from_quat(b['q']);c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;omega=rot.as_rotvec();d=c1-c0;rt=Rotation.from_rotvec(t*omega);center=c0+t*d;pt=rt.apply(P-c0)+center
 axis=axis0 if axisMode=='fixed' else center-b0;axis=axis/N(axis)
 # Conservative smooth maximum/minimum of modeled attachment projections.
 s0=tau*logsumexp(B@axis/tau)+.25;s1=-tau*logsumexp(-pt@axis/tau)-.25;assert s1>s0 and (B@axis<=s0).all()and (pt@axis>=s1).all()
 gamma={'clavicle':0.,'middle':.5,'free-centroid':1.}[gaugeMode];g=center+gamma*rt.apply(freeC-c0)
 return axis,s0,s1,omega,d,center,g
def profile(z,e):
 t=np.clip(np.minimum(z,1-z)/e,0,1);k=1/(1-e);low=k*e*(t*t*t-.5*t*t*t*t);mid=k*(z-e/2);w=np.where(z<e,low,np.where(z>1-e,1-low,mid));d=k*np.where((z<e)|(z>1-e),t*t*(3-2*t),1.);return w,d
def vel(Y,p):
 axis,s0,s1,omega,d,center,g=p;r=Y-center;rr=Y-g;s=Y@axis;z=np.clip((s-s0)/(s1-s0),0,1);w,dw=profile(z,epsilon);dw=dw/(s1-s0);rt=rr-(rr@axis)[:,None]*axis;k=np.cross(axis,omega);b=float(axis@(d+np.cross(omega,g-center)));kr=rt@k;L=np.sum(rt*rt,axis=1);grad=b*.5*rt+(L[:,None]*k+2*kr[:,None]*rt)/8
 return w[:,None]*(d+np.cross(omega,r))-dw[:,None]*grad
def run(V,angle,axisMode,gaugeMode,steps):
 Z=V.copy();params=[make_params(angle,axisMode,gaugeMode,i/(2*steps))for i in range(2*steps+1)];h=1/steps
 for i in range(steps):
  p0,p1,p2=params[2*i:2*i+3];k1=vel(Z,p0);k2=vel(Z+.5*h*k1,p1);k3=vel(Z+.5*h*k2,p1);k4=vel(Z+h*k3,p2);Z+=h*(k1+2*k2+2*k3+k4)/6
 return Z,float(min(p[2]-p[1]for p in params))
out={'scope':__doc__,'softmaxTauMm':tau,'rows':[],'releaseReady':False}
for a in (30,60,90,135,171):
 for epsilon in (.1,.2,.3):
  for mode,gauge in [('centroids','middle'),('centroids','free-centroid'),('fixed','middle')]:
   V,w=run(X,a,mode,gauge,16);P32=(V*S).astype('<f4');b=actual[str(a)]['clavicle'];rigid=Rotation.from_quat(b['q']).apply(X[C==2]-np.array(b['rest'])/S)+np.array(b['p'])/S;err0=float(N(V[C==1]-X[C==1]).max());err2=float(N(V[C==2]-rigid).max())
   if a in (30,60):
    ref=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3);before=float(N(P32[C!=0].astype(float)-ref[C!=0].astype(float)).max()/S);P32[C!=0]=ref[C!=0]
   else:before=None;P32[C==1]=(X[C==1]*S).astype('<f4');P32[C==2]=(rigid*S).astype('<f4')
   f=O/f'dynflat-{int(epsilon*100)}-{mode}-{gauge}-{a}.f32';P32.tofile(f);row={'angle':a,'epsilon':epsilon,'axisMode':mode,'gauge':gauge,'minTransitionMm':w,'trunkTrajectoryErrorMm':err0,'clavicleTrajectoryErrorMm':err2,'pinBeforeOverwriteMm':before,'metrics':metrics(P32.astype(float)/S),'sha':H(P32.tobytes()),'file':f.name};out['rows'].append(row);print(a,epsilon,mode,gauge,row['metrics'],'width',w,flush=True)
(O/'dynamic-flat0330.json').write_text(json.dumps(out,indent=2))
