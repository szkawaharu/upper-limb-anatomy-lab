"""Convex combination of two analytic divergence-free same-owner velocity
fields at each artificial integration time. Keeps exact attachment trajectory
and analytic determinant; explore coupled neighbor tradeoff without changing
geometry/shape acceptance thresholds."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
from scipy.special import logsumexp
D=Path('work0330');A=D/'payload';O=D/'results';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();src=(D/'volume-slab0330.py').read_text();exec(compile(src[:src.index("out={'scope'")],'geometry','exec'));slab=json.load(open(O/'volume-slab0330.json'));broad=json.load(open(O/'fixed-slab0330.json'));actual=broad['actualRig'];freeC=X[C==0].mean(0);b0=B.mean(0)
def params(a,t):
 b=actual[str(a)]['clavicle'];rot=Rotation.from_quat(b['q']);c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;omega=rot.as_rotvec();d=c1-c0;rt=Rotation.from_rotvec(t*omega);center=c0+t*d;pp=rt.apply(P-c0)+center
 row=next(x for x in slab['rows']if x['angle']==a and x['axisMode']=='centers'and x['gauge']=='curl');stat=(np.array(row['axis']),row['s0'],row['s1'],omega,d,center,center)
 axis=center-b0;axis/=N(axis);s0=.15*logsumexp(B@axis/.15)+.25;s1=-.15*logsumexp(-pp@axis/.15)-.25;g=center+.5*rt.apply(freeC-c0);dyn=(axis,s0,s1,omega,d,center,g)
 return stat,dyn
def field(Y,p,gauge):
 axis,s0,s1,omega,d,center,g=p;r=Y-center;rr=Y-g;s=Y@axis;z=np.clip((s-s0)/(s1-s0),0,1);w=z*z*z*(10-15*z+6*z*z);dw=30*z*z*(1-z)*(1-z)/(s1-s0);rigid=d+np.cross(omega,r)
 if gauge=='curl':
  potential=.5*np.cross(d,r)-.5*np.sum(r*r,1)[:,None]*omega;return w[:,None]*rigid+np.cross(dw[:,None]*axis,potential)
 rt=rr-(rr@axis)[:,None]*axis;k=np.cross(axis,omega);b=float(axis@(d+np.cross(omega,g-center)));kr=rt@k;L=np.sum(rt*rt,1);grad=b*.5*rt+(L[:,None]*k+2*kr[:,None]*rt)/8
 return w[:,None]*rigid-dw[:,None]*grad
out={'scope':__doc__,'rows':[],'releaseReady':False}
for a in (30,60):
 pp=[params(a,i/32)for i in range(33)]
 for lam in (0.,.25,.5,.75,1.):
  def vf(Y,p):return (1-lam)*field(Y,p[0],'curl')+lam*field(Y,p[1],'poisson')
  Z=X.copy();h=1/16
  for i in range(16):
   p0,p1,p2=pp[2*i:2*i+3];k1=vf(Z,p0);k2=vf(Z+h*.5*k1,p1);k3=vf(Z+h*.5*k2,p1);k4=vf(Z+h*k3,p2);Z+=h*(k1+2*k2+2*k3+k4)/6
  P32=(Z*S).astype('<f4');ref=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3);P32[C!=0]=ref[C!=0]
  if lam in (0.,1.):
   p=O/(f'slab-centers-curl-{a}.f32'if lam==0 else f'dynslab-centroids-middle-{a}.f32');assert P32.tobytes()==p.read_bytes()
  name=f'hybrid-{int(lam*100)}-{a}.f32';(O/name).write_bytes(P32.tobytes());row={'angle':a,'lambdaDynamic':lam,'sha':H(P32.tobytes()),'metrics':metrics(P32.astype(float)/S),'releaseReady':False};out['rows'].append(row);print(row,flush=True)
(O/'hybrid-divfree0330.json').write_text(json.dumps(out,indent=2))
