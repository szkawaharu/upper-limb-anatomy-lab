"""Fixed source AC pivot, source triangulated surface distance. Adaptive active
samples minimize relative rotation correction; independent triangle audit required."""
import importlib.util
spec=importlib.util.spec_from_file_location("source","work0730/ac-source0730.py");z=importlib.util.module_from_spec(spec);spec.loader.exec_module(z)
import numpy as np,json,sys,time
from scipy.spatial.transform import Rotation as R
from scipy.optimize import minimize
O=z.O;ds={k:z.part(k)for k in ['scapula','clavicle']};N=lambda x:np.linalg.norm(x,axis=-1)
patch=json.loads((O/'ac-patch0730.json').read_text());n=np.array(patch['clavicle']['planeAxes'][2]); n/=N(n)
grid=json.loads((O/'rig-grid0730.json').read_text())['rows']
sets=[]
for k,l in [('scapula','clavicle'),('clavicle','scapula')]:
 X,F,E,_,_=ds[k]; x=z.samples(X,F,E); x=x[N(x)<32];di=ds[l][-1];src=z.dist(di,x);m=src<9; x=x[m];src=src[m]
 sets.append((k,l,x,src,di));print(k,len(x),flush=True)
def decomp(r):
 q=r.as_quat();a=n*np.dot(n,q[:3]);twist=R.from_quat(np.r_[a,q[3]]);swing=r*twist.inv();return swing,twist
def full(rot):
 out=[]
 for k,l,x,src,di in sets:
  xx=(rot if k=='scapula' else rot.inv()).apply(x); d=z.dist(di,xx)
  extra=np.maximum(-d,0)-np.maximum(-src,0)
  out.append((d,{'pair':[k,l],'samples':len(x),'newOver01':int((extra>.1).sum()),'maxExtra':float(extra.max(initial=0)),'absoluteMaxDepth':float(np.maximum(-d,0).max(initial=0)),'minDistance':float(d.min())}))
 return out
def solve(a,p,base,margin=.025):
 bs=full(base)
 # Neutral/stock absolutely clear does not need change.
 if all(m['minDistance']>=margin for d,m in bs) or a==0:
  return {'angle':a,'plane':p,'baseQ':base.as_quat().tolist(),'q':base.as_quat().tolist(),'correctionDeg':0.,'base':[x[1]for x in bs],'candidate':[x[1]for x in bs],'iterations':0,'releaseReady':False}
 s,t=decomp(base)
 init=None
 for f in [.25,.1,.5,0]:
  r=R.from_rotvec(s.as_rotvec()*f)*t
  u=full(r)
  if init is None or min(x[1]['minDistance']for x in u)>min(x[1]['minDistance']for x in init[1]):init=(r,u)
  if min(x[1]['minDistance']for x in u)>=margin:break
 r,u=init
 vv=np.rad2deg((r*base.inv()).as_rotvec())
 act=[]
 for j,((d,_),(b,_)) in enumerate(zip(u,bs)):
  act.append(np.unique(np.r_[np.argsort(d)[:24],np.argsort(b)[:32]]))
 def rr(v):return R.from_rotvec(np.deg2rad(v))*base
 def constraints(v):
  rot=rr(v);allc=[]
  for j,(k,l,x,src,di) in enumerate(sets):
   xx=(rot if k=='scapula' else rot.inv()).apply(x[act[j]])
   allc.append(z.dist(di,xx)-margin)
  return np.concatenate(allc)
 valid=[]
 if min(x[1]['minDistance']for x in u)>=margin:valid.append((N(vv),vv.copy(),u))
 for iteration in range(12):
  sol=minimize(lambda v:np.dot(v,v)/100,vv,jac=lambda v:v/50,method='SLSQP',constraints=[{'type':'ineq','fun':constraints}],bounds=[(-40,40)]*3,options={'maxiter':60,'ftol':1e-9})
  vv=sol.x; v=full(rr(vv));m=min(x[1]['minDistance']for x in v)
  print('iter',a,p,iteration,round(N(vv),4),round(m,5),sol.success,[len(q)for q in act],flush=True)
  if m>=margin-1e-5:
   valid.append((N(vv),vv.copy(),v));break
  changed=False
  for j,(d,_)in enumerate(v):
   ids=np.argsort(d)[:32];ids=ids[d[ids]<margin+1e-5]
   old=len(act[j]);act[j]=np.unique(np.r_[act[j],ids]);changed|=old!=len(act[j])
  if not changed:break
 if valid:_,vv,v=min(valid,key=lambda v:v[0])
 else: v=full(rr(vv))
 return {'angle':a,'plane':p,'baseQ':base.as_quat().tolist(),'q':rr(vv).as_quat().tolist(),'correctionDeg':float(N(vv)),'correctionVectorDeg':vv.tolist(),'base':[x[1]for x in bs],'candidate':[x[1]for x in v],'iterations':iteration+1,'sampleMarginMm':margin,'marginSatisfied':min(x[1]['minDistance']for x in v)>=margin-1e-5,'releaseReady':False}
if __name__=='__main__':
 p=int(sys.argv[1]);angles=[int(v)for v in sys.argv[2:]] or [0,30,60,90,120,135,170,180];out=[]
 for a in angles:
  b=next(x['bones']for x in grid if x['angle']==a and x['plane']==p);t=time.time();v=solve(a,p,z.rel(b));out.append(v);print('DONE',a,p,v['correctionDeg'],[(q['newOver01'],q['maxExtra'],q['absoluteMaxDepth'])for q in v['candidate']],time.time()-t,flush=True);(O/f'ac-closest-p{p}.json').write_text(json.dumps(out,indent=2))
