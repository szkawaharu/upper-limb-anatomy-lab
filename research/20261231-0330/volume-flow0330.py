"""Analytic divergence-free curl transport on the original closed refined
upper-trap source. Rigid moving clavicle owner set enclosed in a flat plateau;
trunk owners outside support along the complete artificial integration path.
Static pose map via RK4, not a proof of clinical motion/actual joint time.
No extra owner pins; no hidden geometry. Candidate surface/contacts separate."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
D=Path('work0330');A=D/'payload';O=D/'results';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');m=json.load(open(A/'trap-compare-manifest.json'))
N=lambda v:np.linalg.norm(v,axis=-1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);T=X[F];ar=N(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]));assert (le>0).all()and(ar>0).all()
P=X[C==2];B=X[C==1];c0=P.mean(0);rad=N(P-c0).max()
def vol(V):
 t=V[F];t=t-V[np.unique(F)].mean(0);return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
def metrics(V):
 t=V[F];e=N(V[E[:,1]]-V[E[:,0]])/le;a=N(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]))/ar
 return {'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'volumeRatio':vol(V)/v0}
v0=vol(X)
def params(a):
 b=m['rig'][str(a)]['clavicle'];rot=Rotation.from_quat(b['q']);c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;omega=rot.as_rotvec();d=c1-c0;v=B-c0;t=np.clip((v@d)/(d@d if np.dot(d,d)>1e-30 else 1),0,1);safe=float(N(v-t[:,None]*d).min());return c1,omega,d,safe
def vf(Y,t,c1,omega,d,inner,outer):
 center=c0+t*d;r=Y-center;L=N(r);u=np.clip((L-inner)/(outer-inner),0,1);w=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(outer-inner);grad=np.divide(r,L[:,None],out=np.zeros_like(r),where=L[:,None]>0)*dw[:,None]
 potential=.5*np.cross(d,r)-.5*np.sum(r*r,1)[:,None]*omega
 return w[:,None]*(d+np.cross(omega,r))+np.cross(grad,potential)
def flow(V,steps,args,start=0,end=1):
 Z=V.copy();h=(end-start)/steps
 for i in range(steps):
  t=start+i*h;k1=vf(Z,t,*args);k2=vf(Z+h*.5*k1,t+h*.5,*args);k3=vf(Z+h*.5*k2,t+h*.5,*args);k4=vf(Z+h*k3,t+h,*args);Z+=h*(k1+2*k2+2*k3+k4)/6
 return Z
out={'scope':__doc__,'clavicleOwnerRadiusMm':float(rad),'rows':[],'releaseReady':False}
for a in (30,60,90):
 c1,omega,d,safe=params(a);print('pose',a,'trunk distance throughout integration',safe,'owner plateau radius',rad,flush=True)
 for inner in (33.,37.,42.):
  for outer0 in (60.,68.,73.):
   outer=min(outer0,safe-1.)
   if outer<=inner+5:continue
   args=(c1,omega,d,inner,outer)
   # All pin trajectories are in exact plateau or outside support analytically;
   # RK4 error on rigid motion checked before exact historic pin overwrite.
   V=flow(X,16,args);P32=(V*S).astype('<f4');err=float(N(V[C==1]-X[C==1]).max());b=m['rig'][str(a)]['clavicle'];rigid=Rotation.from_quat(b['q']).apply(X[C==2]-np.array(b['rest'])/S)+np.array(b['p'])/S;err2=float(N(V[C==2]-rigid).max())
   if a in (30,60):
    ref=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3);pinBefore=float(N(P32[C!=0].astype(float)-ref[C!=0].astype(float)).max()/S);P32[C!=0]=ref[C!=0];assert np.array_equal(P32[C!=0],ref[C!=0])
   else:pinBefore=None;P32[C==1]=(X[C==1]*S).astype('<f4');P32[C==2]=(rigid*S).astype('<f4')
   Z=P32.astype(float)/S;row={'angle':a,'innerMm':inner,'outerMm':outer,'trunkClearanceMm':safe,'rk4Steps':16,'trunkTrajectoryErrorMm':err,'clavicleTrajectoryErrorMm':err2,'maxPinBeforeExactMm':pinBefore,'metrics':metrics(Z),'sha':H(P32.tobytes())}
   f=O/f'flow-{a}-{inner:g}-{outer:g}.f32';P32.tofile(f);row['file']=f.name
   out['rows'].append(row);print(a,inner,round(outer,3),row['metrics'], 'pin',err,err2,flush=True)
(O/'volume-flow0330.json').write_text(json.dumps(out,indent=2))
