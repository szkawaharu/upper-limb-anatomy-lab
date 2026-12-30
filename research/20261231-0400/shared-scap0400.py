"""One common divergence-free ambient deformation of four source muscles
with the same trunk/scapula anchor system. Preserves the ORIGINAL exact
0/1 owner masks and all source positions/index topology; a single map
cannot create continuum overlap between originally disjoint material.
Actual sampled Float32 triangle mesh still needs exact contact audit.
No claim of anatomical attachment for newly rigid-like regions."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
D=Path('work0330');R=Path('/tmp/stock-trap0330');O=Path('work0400/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);rig=json.load(open(D/'payload/trap-compare-manifest.json'))['rig'];keys=('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator');xs=[];ws=[];fs=[];es=[];les=[];ars=[];regions=[];beg=0
for k in keys:
 X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');F=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);ar=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));xs.append(X);ws.append(w);fs.append(F);es.append(E);les.append(le);ars.append(ar);regions.append(slice(beg,beg+len(X)));beg+=len(X)
X=np.concatenate(xs);w=np.concatenate(ws);B=X[w==0];P=X[w==1];c0=P.mean(0);b0=B.mean(0);freeC=X[(w>0)&(w<1)].mean(0)
# Model source plateaus constrained by exact owners only. Fit axis to weights
# across all four equalized by muscle sample count, not just largest mesh.
weight=np.concatenate([np.full(len(v),1/(len(v)*len(xs)))for v in xs]);N1=lambda v:v/N(v)
def quint(z):return z*z*z*(10-15*z+6*z*z)
def parameters(axis,l,h):
 axis=N1(axis);s0=float((B@axis).max())+l;s1=float((P@axis).min())-h;return axis,s0,s1
def loss(q):
 axis,s0,s1=parameters(q[:3],q[3],q[4])
 if s1<=s0+10:return 1e3+(s0+10-s1)**2
 t=quint(np.clip((X@axis-s0)/(s1-s0),0,1));return np.sum(weight*(t-w)**2)
p0=np.r_[N1(c0-b0),.1,.1];opt=minimize(loss,p0,method='Powell',bounds=[(.01,1.5),(-1.5,1.5),(-1.5,1.5),(.05,30),(.05,30)],options={'maxiter':100});axisfit,s0fit,s1fit=parameters(opt.x[:3],opt.x[3],opt.x[4]);print('fit',float(opt.fun),axisfit,s0fit,s1fit,opt.x,flush=True)
A=[('x',np.array([1.,0,0]),.2,.2),('centroids',N1(c0-b0),.2,.2),('fit',axisfit,float(opt.x[3]),float(opt.x[4])),('widefit',axisfit,.2,.2)]
def run(a,axis,l,h,gamma,steps=24):
 b=rig[str(a)]['scapula'];rot=Rotation.from_quat(b['q']);c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;omega=rot.as_rotvec();d=c1-c0;s0=float((B@axis).max()+l)
 def par(t):
  rt=Rotation.from_rotvec(t*omega);center=c0+t*d;pt=rt.apply(P-c0)+center;s1=float((pt@axis).min()-h)
  g=center+gamma*rt.apply(freeC-c0);assert s1-s0>8,(a,s0,s1);return rt,center,s1,g
 params=[par(i/(2*steps))for i in range(2*steps+1)]
 def vel(Y,p):
  rt,center,s1,g=p;r=Y-center;rr=Y-g;z=np.clip((Y@axis-s0)/(s1-s0),0,1);ww=quint(z);dw=30*z*z*(1-z)*(1-z)/(s1-s0);rtan=rr-(rr@axis)[:,None]*axis;k=np.cross(axis,omega);bb=float(axis@(d+np.cross(omega,g-center)));kr=rtan@k;L=np.sum(rtan*rtan,1);grad=bb*.5*rtan+(L[:,None]*k+2*kr[:,None]*rtan)/8
  return ww[:,None]*(d+np.cross(omega,r))-dw[:,None]*grad
 Y=X.copy();dt=1/steps
 for i in range(steps):
  p,q,r=params[2*i:2*i+3];k1=vel(Y,p);k2=vel(Y+.5*dt*k1,q);k3=vel(Y+.5*dt*k2,q);k4=vel(Y+dt*k3,r);Y+=dt*(k1+2*k2+2*k3+k4)/6
 return Y,float(min(p[2]-s0 for p in params))
rows=[]
for mode,axis,l,h in A:
 _,s0,s1=parameters(axis,l,h);ww=quint(np.clip((X@axis-s0)/(s1-s0),0,1));wrmse={k:float(np.sqrt(np.mean((ww[s]-w[s])**2)))for k,s in zip(keys,regions)}
 for a in (30,60,90):
  for gamma in (.0,.5,1.):
   Y,gap=run(a,axis,l,h,gamma);P32=(Y*S).astype('<f4');out=[];curveTag=f'shared-{mode}-{gamma:g}'
   for i,(k,s) in enumerate(zip(keys,regions)):
    Pp=P32[s].copy();Q=np.fromfile(R/f'{k}-{a}.f32','<f4').reshape(-1,3);pin=(ws[i]==0)|(ws[i]==1);pinerr=N(Pp[pin].astype(float)-Q[pin].astype(float))/S;assert pinerr.max(initial=0)<1e-3;Pp[pin]=Q[pin];V=Pp.astype(float)/S;F=fs[i];E=es[i];er=N(V[E[:,1]]-V[E[:,0]])/les[i];ar=N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/ars[i];q={'muscle':k,'edgeBad':int(((er<.5)|(er>2)).sum()),'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'pinErrorMm':float(pinerr.max(initial=0)),'sha':H(Pp.tobytes())};out.append(q);Pp.tofile(O/f'{k}-{curveTag}-{a}.f32')
   row={'mode':mode,'angle':a,'gamma':gamma,'axis':axis.tolist(),'lowerReserveMm':l,'upperReserveMm':h,'minTransitionMm':gap,'sourceWeightRMSE':wrmse,'rows':out};rows.append(row);print(a,curveTag,'gap',round(gap,1),[(q['muscle'],q['edgeBad'],q['areaBad'])for q in out],flush=True)
   (O/'shared-scap0400.json').write_text(json.dumps({'scope':__doc__,'fitLoss':float(opt.fun),'rows':rows,'releaseReady':False},indent=2))
