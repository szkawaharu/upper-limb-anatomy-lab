"""Analytic divergence-free slab flow. The original owner masks have a wide
separating source-axis interval. Blend rigid velocity with a transverse
Poisson correction so div(v)=0, flat exactly rigid on clavicle trajectory
and zero on trunk. Static artificial integration, not actual joint time."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
D=Path('work0330');A=D/'payload';O=D/'results';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');rig=json.load(open(A/'trap-compare-manifest.json'))['rig'];N=lambda v:np.linalg.norm(v,axis=-1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);ar=lambda x:N(np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]]));ar0=ar(X);P=X[C==2];B=X[C==1];c0=P.mean(0);u=c0-B.mean(0);u/=N(u);rad=N(P-c0).max()
def vol(V):
 T=V[F]-V[np.unique(F)].mean(0);return float(np.einsum('ij,ij->i',T[:,0],np.cross(T[:,1],T[:,2])).sum()/6)
v0=vol(X)
def metrics(V):
 e=N(V[E[:,1]]-V[E[:,0]])/le;a=ar(V)/ar0;return {'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'volumeRatio':vol(V)/v0}
def parameters(a):
 b=rig[str(a)]['clavicle'];rot=Rotation.from_quat(b['q']);c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;omega=rot.as_rotvec();d=c1-c0
 # all t in [0,1], sample at 1/128, Lipschitz reserve on projected owner point speed.
 ts=np.linspace(0,1,129);trail=np.concatenate([Rotation.from_rotvec(t*omega).apply(P-c0)+c0+t*d for t in ts]);reserve=(N(omega)*rad+N(d))/256+1e-4
 def gap(axis):
  axis=np.asarray(axis)/N(axis);return float((trail@axis).min()-(B@axis).max()-reserve)
 # Optimize direction using support hull vertices only. All-trail projection later rechecked.
 from scipy.spatial import ConvexHull
 A=trail[ConvexHull(trail).vertices];Z=B[ConvexHull(B).vertices]; 
 def g2(axis):
  axis=np.asarray(axis)/N(axis);return float((A@axis).min()-(Z@axis).max()-reserve)
 opt=minimize(lambda axis:-g2(axis),u,method='Powell',options={'maxiter':100,'xtol':1e-8});v=opt.x/N(opt.x)
 return c1,omega,d,trail,reserve,v,gap
def vf(Y,t,c1,omega,d,axis,s0,s1,gauge):
 center=c0+t*d;r=Y-center;s=Y@axis;z=np.clip((s-s0)/(s1-s0),0,1);w=z*z*z*(10-15*z+6*z*z);dw=30*z*z*(1-z)*(1-z)/(s1-s0)
 rigid=d+np.cross(omega,r)
 # Tangent-plane correction for div(w rigid)=w' times axis dot rigid.
 if gauge=='poisson':
  rt=r-(r@axis)[:,None]*axis;k=np.cross(axis,omega);b=float(axis@d);kr=rt@k;L=np.sum(rt*rt,axis=1);grad=(b*.5)*rt+(L[:,None]*k+2*kr[:,None]*rt)/8
  return w[:,None]*rigid-dw[:,None]*grad
 if gauge=='curl':
  A=.5*np.cross(d,r)-.5*np.sum(r*r,axis=1)[:,None]*omega
  return w[:,None]*rigid+np.cross(dw[:,None]*axis,A)
 raise ValueError
def flow(V,steps,args,start=0,end=1):
 Z=V.copy();h=(end-start)/steps
 for i in range(steps):
  t=start+i*h;k1=vf(Z,t,*args);k2=vf(Z+h*.5*k1,t+h*.5,*args);k3=vf(Z+h*.5*k2,t+h*.5,*args);k4=vf(Z+h*k3,t+h,*args);Z+=h*(k1+2*k2+2*k3+k4)/6
 return Z
out={'scope':__doc__,'rows':[],'releaseReady':False}
for a in (30,60,90):
 c1,omega,d,trail,reserve,v,gap=parameters(a);print('pose',a,'centroid separation',gap(u),'optimized',gap(v),'axis',v,'reserve',reserve,flush=True)
 for mode,axis in [('centers',u),('optimal',v)]:
  s0=float((B@axis).max()+.5);s1=float((trail@axis).min()-reserve-.5);assert s1>s0
  for gauge in ('poisson','curl'):
   args=(c1,omega,d,axis,s0,s1,gauge);Z=flow(X,16,args)
   b=rig[str(a)]['clavicle'];rigid=Rotation.from_quat(b['q']).apply(X[C==2]-np.array(b['rest'])/S)+np.array(b['p'])/S;error=float(N(Z[C==2]-rigid).max());err0=float(N(Z[C==1]-X[C==1]).max())
   P32=(Z*S).astype('<f4')
   if a in (30,60):
    ref=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3);before=float(N(P32[C!=0].astype(float)-ref[C!=0].astype(float)).max()/S);P32[C!=0]=ref[C!=0]
   else:before=None;P32[C==1]=(X[C==1]*S).astype('<f4');P32[C==2]=(rigid*S).astype('<f4')
   f=O/f'slab-{a}-{mode}-{gauge}.f32';P32.tofile(f);row={'angle':a,'axisMode':mode,'gauge':gauge,'axis':axis.tolist(),'s0':s0,'s1':s1,'transitionMm':s1-s0,'rigidOwnerPathMarginMm':.5,'pathLipschitzReserveMm':reserve,'rk4Steps':16,'trunkErrorMm':err0,'clavicleErrorMm':error,'pinMaxBeforeOverwriteMm':before,'metrics':metrics(P32.astype(float)/S),'sha':H(P32.tobytes()),'file':f.name};out['rows'].append(row);print(a,mode,gauge,row['metrics'],'pin',err0,error,flush=True)
(O/'volume-slab0330.json').write_text(json.dumps(out,indent=2))
