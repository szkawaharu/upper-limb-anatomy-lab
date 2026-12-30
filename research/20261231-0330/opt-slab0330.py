"""Numerical parameter screen of smooth divergence-free transport at
difficult 135° actual calibrated pose. No source/owner changes, no threshold
relaxation. Same law tested at other measured poses for selected candidate."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
from scipy.special import logsumexp
D=Path('work0330');A=D/'payload';O=D/'results';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
src=(D/'volume-slab0330.py').read_text();exec(compile(src[:src.index("out={'scope'")],'geometry','exec'))
broad=json.load(open(O/'fixed-slab0330.json'));actual=broad['actualRig'];axis0=np.array(broad['fixedAxis']);b0=B.mean(0);freeC=X[C==0].mean(0);tau=.15
def profile(z,e):
 t=np.clip(np.minimum(z,1-z)/e,0,1);k=1/(1-e);low=k*e*(t*t*t-.5*t*t*t*t);mid=k*(z-e/2);w=np.where(z<e,low,np.where(z>1-e,1-low,mid));d=k*np.where((z<e)|(z>1-e),t*t*(3-2*t),1.);return w,d
def trajectory(a,steps):
 b=actual[str(a)]['clavicle'];rot=Rotation.from_quat(b['q']);c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;omega=rot.as_rotvec();d=c1-c0;frames=[]
 for t in np.linspace(0,1,2*steps+1):
  rt=Rotation.from_rotvec(t*omega);center=c0+t*d;pt=rt.apply(P-c0)+center;g=rt.apply(freeC-c0);frames.append((center,pt,g,omega,d))
 return frames
def run(V,a,beta,gamma,e,steps):
 traj=TRAJ.get((a,steps));
 if traj is None:traj=trajectory(a,steps);TRAJ[(a,steps)]=traj
 params=[]
 for center,pt,g,omega,d in traj:
  axis=center-b0;axis/=N(axis);axis=(1-beta)*axis+beta*axis0;axis/=N(axis);s0=tau*logsumexp(B@axis/tau)+.25;s1=-tau*logsumexp(-pt@axis/tau)-.25
  if s1-s0<15:return None,None
  params.append((axis,s0,s1,omega,d,center,center+gamma*g))
 def vel(Y,p):
  a,s0,s1,omega,d,center,g=p;r=Y-center;rr=Y-g;z=np.clip((Y@a-s0)/(s1-s0),0,1);w,dw=profile(z,e);dw/=s1-s0
  rt=rr-(rr@a)[:,None]*a;k=np.cross(a,omega);b=float(a@(d+np.cross(omega,g-center)));kr=rt@k;L=np.sum(rt*rt,axis=1);grad=b*.5*rt+(L[:,None]*k+2*kr[:,None]*rt)/8
  return w[:,None]*(d+np.cross(omega,r))-dw[:,None]*grad
 Z=V.copy();h=1/steps
 for i in range(steps):
  p0,p1,p2=params[2*i:2*i+3];k1=vel(Z,p0);k2=vel(Z+.5*h*k1,p1);k3=vel(Z+.5*h*k2,p1);k4=vel(Z+h*k3,p2);Z+=h*(k1+2*k2+2*k3+k4)/6
 return Z,float(min(p[2]-p[1]for p in params))
TRAJ={};rows=[];best=None;bestV=None
# Screen same shape thresholds without threshold tuning. 
for beta in (-.2,0.,.2):
 for gamma in (.4,.65,.9):
  for e in (.26,.30,.34,.38):
   V,w=run(X,135,beta,gamma,e,12)
   if V is None:continue
   b=actual['135']['clavicle'];rigid=Rotation.from_quat(b['q']).apply(X[C==2]-np.array(b['rest'])/S)+np.array(b['p'])/S;P32=(V*S).astype('<f4');P32[C==1]=(X[C==1]*S).astype('<f4');P32[C==2]=(rigid*S).astype('<f4');q=metrics(P32.astype(float)/S);row={'beta':beta,'gamma':gamma,'epsilon':e,'angle':135,'minTransitionMm':w,'metrics':q,'sha':H(P32.tobytes())}
   row['loss']=(q['edgeBad']+q['areaBad'],max(.5-q['edgeRange'][0],q['edgeRange'][1]-2,.5-q['areaRange'][0],q['areaRange'][1]-2,0))
   rows.append(row);print(beta,gamma,e,row['loss'],q['edgeRange'],q['areaRange'],flush=True)
   if best is None or tuple(row['loss'])<tuple(best['loss']):best=row;bestV=P32.copy();bestV.tofile(O/'opt-slab-best135.f32')
(O/'opt-slab0330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'best':best,'releaseReady':False},indent=2))
print('BEST',best,flush=True)
