"""Common high-angle ambient map with a moving ellipsoidal soft scapula
support region rather than a single plane that freezes rhomboids.
Hard original trunk/scap source pins unchanged. Soft source-near-bone
locations are explicitly hypotheses, not new anatomical owner metadata.
Curl of scalar support times rigid vector potential, analytic divergence-free."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
D=Path('work0330');R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0500/results');S=.00555;N=lambda a:np.linalg.norm(a,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];X0=[];W0=[];F0=[];E0=[];LL=[];AA=[];slices=[];ti=[];off=0
mt=json.load(open(O/'high-motion-audit0500.json'))
for k in keys:
 x=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);e=np.unique(np.sort(f[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);l=N(x[e[:,1]]-x[e[:,0]]);a=N(np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]]));X0.append(x);W0.append(w);F0.append(f);E0.append(e);LL.append(l);AA.append(a);slices.append(slice(off,off+len(x)));ii=np.array(mt['softSourceScapulaTargetIDs'][k],int);ti.append(ii);off+=len(x)
X=np.concatenate(X0);w=np.concatenate(W0);B=X[w==0];P=X[w==1];soft=np.concatenate([x[ii]for x,ii in zip(X0,ti)]);c0=P.mean(0);gsoft=soft.mean(0);rig0=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(r['bones']['scapula']for r in rig0['stockFrames']if r['angle']==135 and r['yaw']==315);rot=Rotation.from_quat(rig['q']);om=rot.as_rotvec();c1=rot.apply(c0-np.array(rig['rest'])/S)+np.array(rig['p'])/S;d=c1-c0
# Source inverse locations of every hard trunk pin along rigid artificial path.
ts=np.linspace(0,1,65);trail=np.concatenate([Rotation.from_rotvec(t*om).inv().apply(B-(c0+t*d))+c0 for t in ts]);target=np.concatenate([P,soft]);# positive definite ellipsoid orientations from PCA and global axes
_,_,pca=np.linalg.svd(soft-soft.mean(0),full_matrices=False);pca=pca.T
if np.linalg.det(pca)<0:pca[:,0]*=-1
# Use factor normalized radii and orientation. Optimize max target radial
# distance vs min hard-trunk radius over discrete path, then exact
# Lipschitz reserve for remaining time between samples.
def make(par,axes):
 g=np.array(par[:3]);r=np.exp(par[3:]);L=axes@np.diag(1/r);return g,L,r
def radius(Z,g,L):return N((Z-g)@L)
def score(par,axes):
 g,L,r=make(par,axes);rm=radius(target,g,L).max();rb=radius(trail,g,L).min();reserve=np.linalg.norm(L,2)*(N(om)*N(trail-c0).max()+N(d))/128;return -float((rb-reserve)/rm)
centers=[]
for name,axes in [('xyz',np.eye(3)),('pca',pca)]:
 z=(target-gsoft)@axes;r=np.maximum(np.abs(z).max(0),20);ini=np.r_[gsoft,np.log(r)];bounds=[(30,150),(160,340),(20,110)]+[(np.log(20),np.log(220))]*3
 res=minimize(score,ini,args=(axes,),method='Powell',bounds=bounds,options={'maxfev':150,'xtol':.02,'ftol':.001});g,L,r=make(res.x,axes);rm=radius(target,g,L).max();rb=radius(trail,g,L).min();reserve=np.linalg.norm(L,2)*(N(om)*N(trail-c0).max()+N(d))/128;hardP=radius(P,g,L).max();q={'mode':name,'centerMm':g.tolist(),'radiiMm':r.tolist(),'axes':axes.tolist(),'hardPMaxRadius':float(hardP),'softMaxRadius':float(rm),'hardTrunkMinSampledRadius':float(rb),'pathReserveRadius':float(reserve),'outerSafeRadius':float(rb-reserve),'ratio':float((rb-reserve)/rm)};centers.append((q,g,L));print('FIT',q,flush=True)
def profile(z,eps):
 if eps==0:return z*z*z*(10-15*z+6*z*z),30*z*z*(1-z)*(1-z)
 t=np.clip(np.minimum(z,1-z)/eps,0,1);k=1/(1-eps);low=k*eps*(t*t*t-.5*t*t*t*t);mid=k*(z-eps/2);v=np.where(z<eps,low,np.where(z>1-eps,1-low,mid));dv=k*np.where((z<eps)|(z>1-eps),t*t*(3-2*t),1.);return v,dv
def flow(Z,g0,L,inn,out,eps,gamma,steps=24):
 Y=Z.copy();dt=1/steps;G0=g0+gamma*(X.mean(0)-g0)
 def par(t):
  R=Rotation.from_rotvec(t*om);c=c0+t*d;g=R.apply(g0-c0)+c;ga=R.apply(G0-c0)+c;return R,c,g,ga
 pp=[par(i/(2*steps))for i in range(2*steps+1)]
 def vel(Y,p):
  rt,c,g,ga=p;r=Y-ga;u=rt.inv().apply(Y-g);v=u@L;rho=N(v);z=np.clip((rho-inn)/(out-inn),0,1);f,df=profile(z,eps);w0=1-f;dw=-df/(out-inn);grad0=np.divide(v,rho[:,None],out=np.zeros_like(v),where=rho[:,None]>0)@L.T;grad=rt.apply(grad0)*dw[:,None];dc=d+np.cross(om,ga-c);pot=.5*np.cross(dc,r)-.5*np.sum(r*r,1)[:,None]*om
  return w0[:,None]*(d+np.cross(om,Y-c))+np.cross(grad,pot)
 for i in range(steps):
  p,q,r=pp[2*i:2*i+3];a=vel(Y,p);b=vel(Y+.5*dt*a,q);c=vel(Y+.5*dt*b,q);d0=vel(Y+dt*c,r);Y+=dt*(a+2*b+2*c+d0)/6
 return Y
def metrics(Y,tag=None):
 rows=[];loss=0;moveLoss=0;stationary=0
 for k,x,w,s,e,f,ll,aa0,idx in zip(keys,X0,W0,slices,E0,F0,LL,AA,ti):
  p32=(Y[s]*S).astype('<f4');stock=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3);pin=(w==0)|(w==1);pe=N(p32[pin].astype(float)-stock[pin].astype(float))/S;assert pe.max(initial=0)<.002,(k,pe.max())
  p32[pin]=stock[pin];v=p32.astype(float)/S;er=N(v[e[:,1]]-v[e[:,0]])/ll;ar=N(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]))/aa0;en=np.maximum(.5-er,0)+np.maximum(er-2,0);an=np.maximum(.5-ar,0)+np.maximum(ar-2,0);loss+=float(en.sum()+an.sum())
  expect=(1-w[:,None])*x+w[:,None]*(rot.apply(x-c0)+c1);desired=N(expect-x)[idx];mov=N(v-x)[idx];rel=np.divide(mov,desired,out=np.zeros_like(mov),where=desired>.01);# target minimum movement ratio only, soft not hard owner
  moveLoss+=float(np.maximum(.75-rel,0).mean())if len(rel)else 0;stationary+=int((mov<.01).sum());q={'muscle':k,'edgeBad':int((en>0).sum()),'areaBad':int((an>0).sum()),'loss':float(en.sum()+an.sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'hardPinErrorMm':float(pe.max(initial=0)),'nearSourceCount':len(idx),'nearMoving':int((mov>.01).sum()),'nearMotionMedianMm':float(np.median(mov))if len(mov)else 0,'nearBaseMotionMedianMm':float(np.median(desired))if len(rel)else 0,'nearMovementRatioMedian':float(np.median(rel))if len(rel)else 0,'nearWeightedTargetErrorMedianMm':float(np.median(N(v[idx]-expect[idx])))if len(idx)else 0,'sha':H(p32.tobytes())};rows.append(q)
  if tag:p32.tofile(O/f'{k}-{tag}-135.f32')
 return loss,moveLoss,stationary,rows
rows=[];best=[]
for q,g,L in centers:
 rb=q['outerSafeRadius'];hp=q['hardPMaxRadius'];rm=q['softMaxRadius']
 if rb<=hp+.02:print('NO_OWNER_SUPPORT',q['mode'],flush=True);continue
 for frac in (.1,.35,.65,.95):
  inn=max(hp+.01,min(rb-.04,hp+frac*(rm-hp)))
  if inn>=rb-.03:continue
  for eps in (0.,.18,.30):
   for gamma in (-.5,0.,.5):
    out=rb-.01
    Y=flow(X,g,L,inn,out,eps,gamma,steps=20);ls,ml,stationary,rr=metrics(Y)
    tag=f'ellip-{q["mode"]}-{frac:g}-{eps:g}-{gamma:g}';z={'tag':tag,'ellipsoid':q,'innerRadius':float(inn),'outerRadius':float(out),'fraction':frac,'epsilon':eps,'gaugeGamma':gamma,'loss':ls,'moveLoss':ml,'stationarySoft':stationary,'shapeBad':sum(x['edgeBad']+x['areaBad']for x in rr),'rows':rr};rows.append(z);print(tag,'shape',z['shapeBad'],round(ls,3),'stationary',stationary,'moveLoss',round(ml,4),flush=True)
    # Choose multiple tradeoff classes: no collapse of movement metric into shape outcome.
    best=sorted(rows,key=lambda r:(r['stationarySoft']>0,r['moveLoss']>.1,r['loss']))[:3];(O/'scap-ellipsoid0500.json').write_text(json.dumps({'scope':__doc__,'centers':[x[0]for x in centers],'rows':rows,'best':best,'releaseReady':False},indent=2))
final=[]
for z in best:
 q,g,L=next(q for q in centers if q[0]['mode']==z['ellipsoid']['mode']);Y=flow(X,g,L,z['innerRadius'],z['outerRadius'],z['epsilon'],z['gaugeGamma'],steps=32);ls,ml,st,rr=metrics(Y,z['tag']);f={**z,'steps':32,'loss':ls,'moveLoss':ml,'stationarySoft':st,'shapeBad':sum(q['edgeBad']+q['areaBad']for q in rr),'rows':rr};final.append(f);print('FINAL',z['tag'],ls,ml,st,f['shapeBad'],flush=True)
(O/'scap-ellipsoid0500.json').write_text(json.dumps({'scope':__doc__,'centers':[x[0]for x in centers],'rows':rows,'best':best,'final':final,'releaseReady':False},indent=2))
