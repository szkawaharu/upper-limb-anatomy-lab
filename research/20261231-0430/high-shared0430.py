"""High-angle 135-degree shared five-muscle source field screen. Preserve
all exact source pins and one divergence-free ambient map; compare broad
axis, smooth plateau profile and gauge, actual scapular rigid transform.
Static research shape screen, no contact or anatomical acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
from scipy.spatial.transform import Rotation
from scipy.spatial import ConvexHull
from scipy.optimize import minimize
D=Path('work0330');R=Path('/tmp/stock-trap-high0330');O=Path('work0430/results');S=.00555;N=lambda v:np.linalg.norm(v,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();klist=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];xs=[];ws=[];fs=[];es=[];ll=[];aa=[];regions=[];start=0
for k in klist:
 X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');F=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=0),axis=0) if False else np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)
 xs.append(X);ws.append(w);fs.append(F);es.append(E);ll.append(N(X[E[:,1]]-X[E[:,0]]));aa.append(N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]])));regions.append(slice(start,start+len(X)));start+=len(X)
X=np.concatenate(xs);w=np.concatenate(ws);B=X[w==0];P=X[w==1];c0=P.mean(0);fc=X[(w>0)&(w<1)].mean(0);bc=B.mean(0);N1=lambda z:z/N(z)
rig=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));b=next(q['bones']['scapula']for q in rig['stockFrames']if q['angle']==135 and q['yaw']==315);rot=Rotation.from_quat(b['q']);om=rot.as_rotvec();c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;d=c1-c0
Bh=B[ConvexHull(B).vertices];Ph=P[ConvexHull(P).vertices];trail=np.concatenate([Rotation.from_rotvec(t*om).apply(Ph-c0)+c0+t*d for t in np.linspace(0,1,65)]);A=trail[ConvexHull(trail).vertices];reserve=(N(om)*N(Ph-c0).max()+N(d))/128
def gap(v):
 v=N1(v);return float((A@v).min()-(Bh@v).max()-reserve)
u=N1(c0-bc);fit=np.array([.73820997,.12383421,.66310717]);opt=minimize(lambda v:-gap(v),u,method='Powell',options={'maxiter':100});best=N1(opt.x);print('gap',gap(np.array([1.,0,0])),gap(fit),gap(u),gap(best),best,flush=True)
def profile(z,eps):
 if eps==0:return z*z*z*(10-15*z+6*z*z),30*z*z*(1-z)*(1-z)
 t=np.clip(np.minimum(z,1-z)/eps,0,1);k=1/(1-eps);low=k*eps*(t*t*t-.5*t*t*t*t);mid=k*(z-eps/2);v=np.where(z<eps,low,np.where(z>1-eps,1-low,mid));dv=k*np.where((z<eps)|(z>1-eps),t*t*(3-2*t),1.);return v,dv
def flow(X,axis,gamma,eps,mix=0.,gShift=None,steps=24):
 Y=X.copy();dt=1/steps;gShift=np.zeros(3)if gShift is None else np.array(gShift)
 def par(t):
  rt=Rotation.from_rotvec(t*om);center=c0+t*d;pa=rt.apply(Ph-c0)+center;ax=N1((1-mix)*axis+mix*N1(center-bc));s0=float((Bh@ax).max()+.2);s1=float((pa@ax).min()-.2);g=center+rt.apply(gamma*(fc-c0)+gShift)
  if s1-s0<5:raise ValueError('gap')
  return center,ax,s0,s1,g
 params=[par(i/(2*steps))for i in range(2*steps+1)]
 def vel(Z,p):
  cen,ax,s0,s1,g=p;r=Z-cen;rr=Z-g;z=np.clip((Z@ax-s0)/(s1-s0),0,1);ww,dw=profile(z,eps);dw/=s1-s0;rt=rr-(rr@ax)[:,None]*ax;k=np.cross(ax,om);bb=float(ax@(d+np.cross(om,g-cen)));kr=rt@k;L=np.sum(rt*rt,1);grad=.5*bb*rt+(L[:,None]*k+2*kr[:,None]*rt)/8
  return ww[:,None]*(d+np.cross(om,r))-dw[:,None]*grad
 for i in range(steps):
  p,q,r=params[2*i:2*i+3];k1=vel(Y,p);k2=vel(Y+.5*dt*k1,q);k3=vel(Y+.5*dt*k2,q);k4=vel(Y+dt*k3,r);Y+=dt*(k1+2*k2+2*k3+k4)/6
 return Y,float(min(p[3]-p[2]for p in params))
def calc(Y,save=None):
 rows=[];loss=0.
 for i,(k,s)in enumerate(zip(klist,regions)):
  P32=(Y[s]*S).astype('<f4');p0=np.fromfile(R/f'{k}-135.f32','<f4').reshape(-1,3);pin=(ws[i]==0)|(ws[i]==1);pe=N(P32[pin].astype(float)-p0[pin].astype(float))/S;assert pe.max(initial=0)<.001;P32[pin]=p0[pin];V=P32.astype(float)/S;E=es[i];F=fs[i];er=N(V[E[:,1]]-V[E[:,0]])/ll[i];ar=N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/aa[i];en=np.maximum(.5-er,0)+np.maximum(er-2,0);an=np.maximum(.5-ar,0)+np.maximum(ar-2,0);loss+=float(en.sum()+an.sum());q={'muscle':k,'edgeBad':int((en>0).sum()),'areaBad':int((an>0).sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'loss':float(en.sum()+an.sum()),'ownerErrorBeforeExactMm':float(pe.max(initial=0)),'sha':H(P32.tobytes())};rows.append(q)
  if save:P32.tofile(O/f'{k}-{save}-135.f32')
 return loss,rows
rows=[];selected=[]
for axisName,ax in [('x',np.array([1.,0,0])),('fit',fit),('centroid',u),('maxgap',best)]:
 for eps in (0.,.18,.30):
  for gm in (-.25,.25,.75,1.25):
   for mix in (0.,.5):
    try:Y,gg=flow(X,N1(ax),gm,eps,mix,steps=20);loss,q=calc(Y)
    except ValueError:continue
    name=f'high-{axisName}-{eps:g}-{gm:g}-{mix:g}';r={'name':name,'axis':N1(ax).tolist(),'gamma':gm,'epsilon':eps,'dynamicMix':mix,'gapMm':gg,'loss':loss,'bad':sum(x['edgeBad']+x['areaBad']for x in q),'rows':q};rows.append(r);print(name,'bad',r['bad'],'loss',round(loss,3),flush=True)
    if len(selected)<4 or (r['loss'],r['bad'])<max((p['loss'],p['bad'])for p in selected):
     selected.append(r);selected=sorted(selected,key=lambda p:(p['loss'],p['bad']))[:4]
    (O/'high-shared0430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'selected':selected,'releaseReady':False},indent=2))
# Retain best exact buffers at 32 steps, no shape threshold relaxation.
final=[]
for r in selected:
 Y,gg=flow(X,np.array(r['axis']),r['gamma'],r['epsilon'],r['dynamicMix'],steps=32);loss,q=calc(Y,r['name']);final.append({**r,'steps':32,'gapMm':gg,'loss':loss,'bad':sum(x['edgeBad']+x['areaBad']for x in q),'rows':q});print('BEST32',r['name'],loss,final[-1]['bad'],flush=True)
(O/'high-shared0430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'selected':selected,'final':final,'releaseReady':False},indent=2))
