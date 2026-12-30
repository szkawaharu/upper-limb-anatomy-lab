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
for p,a in [(20,90),(20,120),(20,180),(40,120),(40,170),(40,180),(0,180)]:
 b=next(v['bones']for v in grid['rows']if v['plane']==p and v['angle']==a);S=R.from_quat(b['scapula']['q']);H=R.from_quat(b['humerus']['q']);r0=S.inv()*H;base=calc(r0);ids=[np.argsort(d)[:48]for d in base];vv=np.zeros(3)
 def rr(v):return R.from_rotvec(np.deg2rad(v))*r0
 def cons(v):return np.concatenate(calc(rr(v),ids))-.04
 for i in range(12):
  sol=minimize(lambda v:v@v,vv,jac=lambda v:2*v,method='SLSQP',constraints=[{'type':'ineq','fun':cons}],bounds=[(-25,25)]*3,options={'maxiter':100,'ftol':1e-9});vv=sol.x;d=calc(rr(vv));mn=min(q.min()for q in d)
  print('iter',p,a,i,sol.success,N(vv),mn,flush=True)
  if mn>=.04-1e-5:break
  changed=False
  for j,q in enumerate(d):
   ixs=np.argsort(q)[:32];ixs=ixs[q[ixs]<.04+1e-5];old=len(ids[j]);ids[j]=np.unique(np.r_[ids[j],ixs]);changed|=len(ids[j])!=old
  if not changed:break
 Sn=H*rr(vv).inv();oldGH=np.array(b['humerus']['p'])/z.S-z.ac;oldAC=np.array(b['scapula']['p'])/z.S-z.ac
 newAC=oldGH-Sn.apply(gh) # if rotate scapula about common GH, AC shifts.
 # If instead maintain existing AC pivot, GH follows scapula and humerus.
 newGH=oldAC+Sn.apply(gh)
 r={'plane':p,'angle':a,'correctionDeg':float(N(vv)),'relativeCorrectionDeg':vv.tolist(),'baseMin':[float(q.min())for q in base],'candidateMin':[float(q.min())for q in d],'marginPass':bool(mn>=.04-1e-5),'scapulaQ':Sn.as_quat().tolist(),'ACshiftIfGHFixedMm':float(N(newAC-oldAC)),'GHshiftIfACFixedMm':float(N(newGH-oldGH)),'releaseReady':False};out.append(r);(O/'gh-feasible0730.json').write_text(json.dumps(out,indent=2));print('DONE',r,flush=True)
