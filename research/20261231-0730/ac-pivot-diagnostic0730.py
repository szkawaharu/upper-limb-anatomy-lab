"""Feasibility-only diagnostic: original rotations held; quantify how much
relative free displacement would be required to clear the source AC surfaces,
and what equivalent pivot offset that implies. Existing AC/SC/GH anchors
remain unchanged; neither sliding nor a new pivot is adopted."""
import importlib.util
spec=importlib.util.spec_from_file_location("source","work0730/ac-source0730.py");z=importlib.util.module_from_spec(spec);spec.loader.exec_module(z)
import numpy as np,json
from scipy.spatial.transform import Rotation as R
from scipy.optimize import minimize
O=z.O;ds={k:z.part(k)for k in ['scapula','clavicle']};N=lambda x:np.linalg.norm(x,axis=-1)
patch=json.loads((O/'ac-patch0730.json').read_text());n=np.array(patch['clavicle']['planeAxes'][2]);n/=N(n)
sets=[]
for k,l in [('scapula','clavicle'),('clavicle','scapula')]:
 X,F,E,_,_=ds[k];x=z.samples(X,F,E);x=x[N(x)<32];di=ds[l][-1];src=z.dist(di,x);m=src<9
 sets.append((k,l,x[m],di))
def calc(r,t,ids=None):
 out=[]
 for j,(k,l,x,di) in enumerate(sets):
  if ids is not None:x=x[ids[j]]
  if k=='scapula':v=r.apply(x)+t
  else:v=r.inv().apply(x-t)
  out.append(z.dist(di,v))
 return out
def solve(a,p,b):
 r=z.rel(b);base=calc(r,np.zeros(3));mn=min(q.min()for q in base)
 if mn>=.04 or a==0:return {'angle':a,'plane':p,'baseMin':float(mn),'sourceUnchanged':True,'translationMm':[0,0,0],'normMm':0,'releaseReady':False}
 lo=0.;hi=8.
 for _ in range(13):
  mid=(lo+hi)/2;d=calc(r,n*mid)
  if min(q.min()for q in d)<.04:lo=mid
  else:hi=mid
 t=n*hi;initial=calc(r,t);ids=[np.unique(np.r_[np.argsort(q)[:24],np.argsort(v)[:24]])for q,v in zip(base,initial)]
 def cons(v):return np.concatenate(calc(r,v,ids))-.04
 for it in range(10):
  sol=minimize(lambda v:v@v,t,jac=lambda v:2*v,method='SLSQP',constraints=[{'type':'ineq','fun':cons}],bounds=[(-8,8)]*3,options={'maxiter':60,'ftol':1e-10});t=sol.x;d=calc(r,t)
  if min(q.min()for q in d)>=.04-1e-5:break
  for j,q in enumerate(d):ids[j]=np.unique(np.r_[ids[j],np.argsort(q)[:24]])
 A=np.eye(3)-r.as_matrix();p0=np.linalg.pinv(A,rcond=1e-10)@t;err=N(A@p0-t)
 # rotation-compatible fixed common pivot correction: translation must
 # lie normal to relative rotation axis. Solve constrained p directly.
 def cp(v):return np.concatenate(calc(r,A@v,ids))-.04
 sv=p0
 for it in range(10):
  sol=minimize(lambda v:v@v,sv,jac=lambda v:2*v,method='SLSQP',constraints=[{'type':'ineq','fun':cp}],bounds=[(-15,15)]*3,options={'maxiter':60,'ftol':1e-9});sv=sol.x;dd=calc(r,A@sv)
  if min(q.min()for q in dd)>=.04-1e-5:break
  for j,q in enumerate(dd):ids[j]=np.unique(np.r_[ids[j],np.argsort(q)[:24]])
 pts=np.load(O/'ac-patch-clavicle.npz')['midpoint'];pm=pts.mean(0);U=np.array(patch['clavicle']['planeAxes']);xy=(pts-pm)@U.T;v=(sv-pm)@U.T
 return {'angle':a,'plane':p,'baseMin':float(mn),'normalTranslationMm':hi,'translationMm':t.tolist(),'normMm':float(N(t)),'translatedMin':float(min(q.min()for q in d)),'freeEquivalentPivotMm':p0.tolist(),'equivalenceResidualMm':float(err),'bestFixedPivotOffsetMm':sv.tolist(),'bestFixedPivotNormMm':float(N(sv)),'pivotMin':float(min(q.min()for q in dd)),'patchCoord':v.tolist(),'patchCoordMin':xy.min(0).tolist(),'patchCoordMax':xy.max(0).tolist(),'oldPivotDisconnectionMm':float(N(A@sv)),'releaseReady':False}
grid=json.loads((O/'rig-grid0730.json').read_text())['rows'];out=[]
for p in [0,40,90]:
 for a in [60,90,135]:
  b=next(v['bones']for v in grid if v['plane']==p and v['angle']==a);r=solve(a,p,b);out.append(r);print(r,flush=True);(O/'ac-pivot-diagnostic0730.json').write_text(json.dumps(out,indent=2))
