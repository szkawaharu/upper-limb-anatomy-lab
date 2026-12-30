"""Divergence-free spatial chart flow on original neighboring source
meshes. Curl of scalar field times rigid-velocity vector potential, C2
smooth clamps, exact original endpoint trajectories (verified). Fitted
weights are only an alternative research field. Artificial static path,
not true joint time; nonmanifold source shells prevent shell-volume claims."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap0330');O=Path('work0400/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);rig=json.load(open(D/'payload/trap-compare-manifest.json'))['rig'];fits=json.load(open(O/'neighbor-chart0400.json'))['fits'];rows=[]
# C2 smooth identity-like clamp in narrow edge band: h(0)=h'(0)=h''(0)=0,h(1)=1,h'(1)=1,h''(1)=0.
def clamp(v,eps=.015):
 t=np.clip(v,0,1);dv=((v>0)&(v<1)).astype(float)
 for upper in (False,True):
  a=1-v if upper else v;m=(a>0)&(a<eps);u=a[m]/eps
  val=eps*(6*u**3-8*u**4+3*u**5);slope=18*u**2-32*u**3+15*u**4
  t[m]=1-val if upper else val;dv[m]=slope
 return t,dv
def field(Z,fit):
 c=np.array(fit['sourceCenterMm']);s=np.array(fit['sourceScaleMm']);ex=np.array(fit['terms']);coef=np.array(fit['coef']);x=(Z-c)/s
 # Evaluate monomials and derivatives without singular divisions.
 pow=np.stack([x**i for i in range(5)],axis=2)
 A=np.ones((len(Z),len(ex)))
 for j in range(3):A*=pow[:,j,ex[:,j]]
 raw=A@coef;g=np.zeros((len(Z),3))
 for j in range(3):
  A=np.ones((len(Z),len(ex)))
  for l in range(3):A*=pow[:,l,np.maximum(ex[:,l]-(l==j),0)]
  g[:,j]=A@(coef*ex[:,j])/s[j]
 w,fac=clamp(raw);return w,g*fac[:,None]
def flow(Z,fit,a,frame,gauge,steps):
 b=rig[str(a)]['scapula'];rot=Rotation.from_quat(b['q']);omega=rot.as_rotvec();c=np.array(fit['sourceCenterMm']);c1=rot.apply(c-np.array(b['rest'])/S)+np.array(b['p'])/S;d=c1-c;Y=Z.copy()
 def vel(Y,t):
  rt=Rotation.from_rotvec(frame*t*omega);p0=c+t*d;fc=c+frame*t*d;U=rt.inv().apply(Y-fc)+c;w,grad=field(U,fit);g=rt.apply(grad)
  # Gauge translated along interpolated rigid chart, preserving curl.
  center=p0+Rotation.from_rotvec(t*omega).apply(gauge)
  r=Y-center;dc=d+np.cross(omega,center-p0);A=.5*np.cross(dc,r)-.5*np.sum(r*r,1)[:,None]*omega
  return w[:,None]*(d+np.cross(omega,Y-p0))+np.cross(g,A)
 h=1/steps
 for i in range(steps):
  t=i*h;k1=vel(Y,t);k2=vel(Y+.5*h*k1,t+.5*h);k3=vel(Y+.5*h*k2,t+.5*h);k4=vel(Y+h*k3,t+h);Y+=h*(k1+2*k2+2*k3+k4)/6
 return Y
for k in ('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator'):
 X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');pin=(w==0)|(w==1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);l=N(X[E[:,1]]-X[E[:,0]]);ar=lambda z:N(np.cross(z[F[:,1]]-z[F[:,0]],z[F[:,2]]-z[F[:,0]]));ar0=ar(X)
 frame=1. if (w==1).any() else 0. if (w==0).any() else .5
 for degree in (2,3,4):
  fit=next(x for x in fits if x['muscle']==k and x['degree']==degree)
  for a in (30,60,90):
   for gm,gauge in [('centroid',np.zeros(3)),('scap',np.array(rig['0']['scapula']['rest'])/S-X.mean(0))]:
    Y=flow(X,fit,a,frame,gauge,16);P=(Y*S).astype('<f4');Q=np.fromfile(R/f'{k}-{a}.f32','<f4').reshape(-1,3);err=N(P[pin].astype(float)-Q[pin].astype(float))/S
    # retain exact bytes only after verifying analytic endpoint error.
    if err.max(initial=0)>1e-3:print('PIN_FAIL',k,degree,a,gm,err.max(),flush=True);continue
    P[pin]=Q[pin];Y=P.astype(float)/S;e=N(Y[E[:,1]]-Y[E[:,0]])/l;v=ar(Y)/ar0
    row={'muscle':k,'degree':degree,'angle':a,'gauge':gm,'gaugeMm':gauge.tolist(),'frame':frame,'pinMaxErrorBeforeExactMm':float(err.max(initial=0)),'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((v<.5)|(v>2)).sum()),'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(v.min()),float(v.max())],'maxMoveFromStockMm':float(N(Y-Q.astype(float)/S).max()),'candidateSHA':H(P.tobytes())};rows.append(row);P.tofile(O/f'{k}-curl{degree}-{gm}-{a}.f32');print(k,degree,a,gm,row['edgeBad'],row['areaBad'],'pin',row['pinMaxErrorBeforeExactMm'],flush=True)
    (O/'neighbor-curl0400.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
