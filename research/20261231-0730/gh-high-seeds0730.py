"""GH-only relative rotation feasibility at actual colliding source poses:
preserve humeral world orientation and common original GH point, identify
minimal change to scapular orientation. SC/AC chain not solved here; no
candidate adopted or clinical claim."""
import importlib.util
sp=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(sp);sp.loader.exec_module(z)
import numpy as np,json,sys
from scipy.spatial.transform import Rotation as R
from scipy.optimize import minimize
O=z.O;N=lambda x:np.linalg.norm(x,axis=-1);grid=json.loads((O/'rig-grid0730.json').read_text());gh=np.array(grid['fixture']['landmarks']['GH'])/z.S-z.ac;sc=np.array(grid['fixture']['landmarks']['SC'])/z.S-z.ac;ds={k:z.part(k)for k in ['scapula','humerus']};sets=[]
for k,l in [('humerus','scapula'),('scapula','humerus')]:
 X,F,E,_,_=ds[k];x=z.samples(X,F,E);x=x[N(x-gh)<65];sets.append((k,l,x,ds[l][-1]))
def calc(r,ids=None):
 out=[]
 for j,(k,l,x,di) in enumerate(sets):
  if ids is not None:x=x[ids[j]]
  xx=(r if k=='humerus' else r.inv()).apply(x-gh)+gh
  v=ds[l][0];lb=N(np.maximum(np.maximum(v.min(0)-xx,xx-v.max(0)),0));m=lb<.2;d=lb.copy();d[m]=z.dist(di,xx[m]);out.append(d)
 return out
out=[]
for p,a in [(20,180),(40,180),(0,180)]:
 b=next(v['bones']for v in grid['rows']if v['plane']==p and v['angle']==a);S=R.from_quat(b['scapula']['q']);H=R.from_quat(b['humerus']['q']);r0=S.inv()*H;base=calc(r0)
 def rr(v):return R.from_rotvec(np.deg2rad(v))*r0
 seeds=[]
 for pp,aa in [(p,150),(p,85),(65,a),(90,a),(90,135),(0,170)]:
  bb=next(v['bones']for v in grid['rows']if v['plane']==pp and v['angle']==aa);r=R.from_quat(bb['scapula']['q']).inv()*R.from_quat(bb['humerus']['q']);v=np.rad2deg((r*r0.inv()).as_rotvec());d=calc(r);mn=min(q.min()for q in d)
  seeds.append((float(N(v)),v,d,mn,pp,aa));print('seed',p,a,pp,aa,N(v),mn,flush=True)
 good=[x for x in seeds if x[3]>=.04]
 if not good:continue
 _,v,d,_,pp,aa=min(good,key=lambda x:x[0]);ids=[np.unique(np.r_[np.argsort(q)[:48],np.argsort(w)[:48]])for q,w in zip(base,d)]
 def cons(v):return np.concatenate(calc(rr(v),ids))-.04
 best=(N(v),v.copy(),d)
 for i in range(12):
  sol=minimize(lambda v:v@v,v,jac=lambda v:2*v,method='SLSQP',constraints=[{'type':'ineq','fun':cons}],bounds=[(-65,65)]*3,options={'maxiter':100,'ftol':1e-9});v=sol.x;d=calc(rr(v));mn=min(q.min()for q in d);print('iter',p,a,i,sol.success,N(v),mn,flush=True)
  if mn>=.04-1e-5:
   if N(v)<best[0]:best=(N(v),v.copy(),d)
   break
  changed=False
  for j,q in enumerate(d):
   ix=np.argsort(q)[:32];ix=ix[q[ix]<.04+1e-5];old=len(ids[j]);ids[j]=np.unique(np.r_[ids[j],ix]);changed|=old!=len(ids[j])
  if not changed:break
 _,v,d=best;Sn=H*rr(v).inv();oldGH=np.array(b['humerus']['p'])/z.S-z.ac;oldAC=np.array(b['scapula']['p'])/z.S-z.ac;newAC=oldGH-Sn.apply(gh)
 row={'plane':p,'angle':a,'seedPlane':pp,'seedAngle':aa,'correctionDeg':float(N(v)),'relativeCorrectionDeg':v.tolist(),'candidateMin':[float(q.min())for q in d],'scapulaQ':Sn.as_quat().tolist(),'ACshiftIfGHFixedMm':float(N(newAC-oldAC)),'releaseReady':False};out.append(row);(O/'gh-high-seeds0730.json').write_text(json.dumps(out,indent=2));print('DONE',row,flush=True)
