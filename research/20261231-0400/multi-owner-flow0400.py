"""Common three-anchor ambient curl map: clavicle base followed by localized
scapula-relative correction. Uses same 5 source muscles, preserves every
original exact owner trajectory. Both stages analytic divergence-free.
Research only; discretized contact and shape measured separately."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
D=Path('work0330');A=D/'payload';O=Path('work0400/results');R=Path('/tmp/stock-trap0330/reference');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);rig=json.load(open(A/'trap-compare-manifest.json'))['rig']
Xu=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);Fu=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);Cu=np.fromfile(A/'trap-owner.u8','u1');xs=[Xu];fs=[Fu];owners=[Cu];keys=('v59TrapUpper','v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator')
for k in keys[1:]:
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);c=np.zeros(len(X),'u1');c[w==0]=1;c[w==1]=3;xs.append(X);fs.append(F);owners.append(c)
X=np.concatenate(xs);C=np.concatenate(owners);B=X[C==1];K=X[C==2];P=X[C==3];freeC=X[C==0].mean(0);regions=[];ee=[];ll=[];aa=[];i=0
for V,F in zip(xs,fs):
 regions.append(slice(i,i+len(V)));i+=len(V);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);ee.append(E);ll.append(N(V[E[:,1]]-V[E[:,0]]));aa.append(N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]])))
gap=json.load(open(O/'multi-owner-gap0400.json'))['rows'];rows=[]
def rigid(b,V):return Rotation.from_quat(b['q']).apply(V-np.array(b['rest'])/S)+np.array(b['p'])/S
def quint(z):return z*z*z*(10-15*z+6*z*z)
def rk(Y,func,steps=32):
 Y=Y.copy();h=1/steps
 for i in range(steps):
  t=i*h;k1=func(Y,t);k2=func(Y+h*.5*k1,t+h*.5);k3=func(Y+h*.5*k2,t+h*.5);k4=func(Y+h*k3,t+h);Y+=h*(k1+2*k2+2*k3+k4)/6
 return Y
def first(ang,axis,s0,s1,gm,steps=32):
 b=rig[str(ang)]['clavicle'];c0=K.mean(0);c1=rigid(b,c0[None])[0];d=c1-c0;om=Rotation.from_quat(b['q']).as_rotvec()
 def vel(Y,t):
  center=c0+t*d;rr=Y-center;R=Rotation.from_rotvec(t*om);gauge=center+gm*R.apply(freeC-c0);r=Y-gauge;z=np.clip((Y@axis-s0)/(s1-s0),0,1);w=quint(z);dw=30*z*z*(1-z)*(1-z)/(s1-s0)
  rt=r-(r@axis)[:,None]*axis;k=np.cross(axis,om);b=float(axis@(d+np.cross(om,gauge-center)));kr=rt@k;L=np.sum(rt*rt,axis=1);g=.5*b*rt+(L[:,None]*k+2*kr[:,None]*rt)/8
  return w[:,None]*(d+np.cross(om,rr))-dw[:,None]*g
 return rk(X,vel,steps)
def second(Y,ang,axis,s0,s1,radius,gm,steps=32):
 b=rig[str(ang)];K1=rigid(b['clavicle'],K);P1=rigid(b['clavicle'],P);P2=rigid(b['scapula'],P);c=P1.mean(0);d=P2.mean(0)-c;om=(Rotation.from_quat(b['scapula']['q'])*Rotation.from_quat(b['clavicle']['q']).inv()).as_rotvec();pr=N(P1-c).max();inner=pr+1.;outer=max(radius,inner+2)
 def vel(Z,t):
  cen=c+t*d;r=Z-cen;gauge=cen+gm*Rotation.from_rotvec(t*om).apply(np.array([0.,0.,15.]));q=Z-gauge;dc=d+np.cross(om,gauge-cen)
  s=np.clip((Z@axis-s0)/(s1-s0),0,1);w=quint(s);dw=30*s*s*(1-s)*(1-s)/(s1-s0)
  L=N(r);z=np.clip((L-inner)/(outer-inner),0,1);u=1-quint(z);du=-30*z*z*(1-z)*(1-z)/(outer-inner);gu=np.divide(r,L[:,None],out=np.zeros_like(r),where=L[:,None]>0)*du[:,None];g=u[:,None]*dw[:,None]*axis+w[:,None]*gu;v=w*u
  pot=.5*np.cross(dc,q)-.5*np.sum(q*q,1)[:,None]*om
  return v[:,None]*(d+np.cross(om,r))+np.cross(g,pot)
 return rk(Y,vel,steps)
for row in gap:
 a=row['angle'];j0=row['base'];j1=row['relative'];axis0=np.array(j0['axis']);s0=j0['fixedMax']+.2;s1=j0['pathMin']-j0['lipschitzReserveMm']-.2;axis1=np.array(j1['axis']);t0=j1['fixedMax']+.1;t1=j1['pathMin']-j1['lipschitzReserveMm']-.1
 for gm0 in (0.,.5,1.):
  Y=first(a,axis0,s0,s1,gm0);target=np.concatenate([B,rigid(rig[str(a)]['clavicle'],K),rigid(rig[str(a)]['clavicle'],P)]);got=np.concatenate([Y[C==1],Y[C==2],Y[C==3]]);err=N(got-target).max();assert err<.001,(a,gm0,err)
  for rad in (18.,25.,35.,50.):
   Z=second(Y,a,axis1,t0,t1,rad,0);target=np.concatenate([B,rigid(rig[str(a)]['clavicle'],K),rigid(rig[str(a)]['scapula'],P)]);got=np.concatenate([Z[C==1],Z[C==2],Z[C==3]]);err=N(got-target).max();assert err<.002,(a,gm0,rad,err)
   tag=f'multi-{gm0:g}-{rad:g}';out=[]
   for i,(k,s) in enumerate(zip(keys,regions)):
    V=Z[s];P32=(V*S).astype('<f4');pin=owners[i]!=0
    if i==0 and a in (30,60):Q=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3);errp=N(P32[pin].astype(float)-Q[pin].astype(float))/S;assert errp.max(initial=0)<.001;P32[pin]=Q[pin]
    elif i!=0:Q=np.fromfile(R.parent/f'{k}-{a}.f32','<f4').reshape(-1,3);errp=N(P32[pin].astype(float)-Q[pin].astype(float))/S;assert errp.max(initial=0)<.001;P32[pin]=Q[pin]
    V=P32.astype(float)/S;E=ee[i];F=fs[i];er=N(V[E[:,1]]-V[E[:,0]])/ll[i];ar=N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/aa[i];q={'muscle':k,'edgeBad':int(((er<.5)|(er>2)).sum()),'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'sha':H(P32.tobytes())};out.append(q);P32.tofile(O/f'{k}-{tag}-{a}.f32')
   r={'angle':a,'tag':tag,'baseGauge':gm0,'secondaryRadiusMm':rad,'maxOwnerTrajectoryErrorMm':float(err),'rows':out};rows.append(r);print(a,tag,[(q['muscle'],q['edgeBad'],q['areaBad'])for q in out],'pin',err,flush=True);(O/'multi-owner-flow0400.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
