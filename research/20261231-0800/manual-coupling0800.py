"""Separate source-articular manual-axial coupling feasibility. Keep the
requested humeral orientation EXACT, rotate scapula around its source AC
point and allow a small independent source-normal AC translation, follow
the original GH rest attachment with the humerus. Clavicle rotation stays
original. This is not a fixed-point AC solution or clinical validation."""
import importlib.util
sp=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(sp);sp.loader.exec_module(z)
from pathlib import Path
import numpy as np,json,time
from scipy.spatial.transform import Rotation as R
from scipy.optimize import minimize
O=Path('work0800/results');S=z.S;N=lambda a:np.linalg.norm(a,axis=-1);data=json.load(open(O/'gh-ac-combined0800.json'))['rows'];g=json.load(open('work0730/results/rig-grid0730.json'));L={k:np.array(v)/S-z.ac for k,v in g['fixture']['landmarks'].items()};gh=L['GH'];shaft=L['EL']-gh;shaft/=N(shaft);n=np.array(json.load(open('work0730/results/ac-patch0730.json'))['clavicle']['planeAxes'][2]);n/=N(n);ds={k:z.part(k)for k in ['scapula','clavicle','humerus']}
sets=[]
for k,l,c,radius in [('scapula','clavicle',np.zeros(3),35),('clavicle','scapula',np.zeros(3),35),('humerus','scapula',gh,65),('scapula','humerus',gh,65)]:
 X,F,E,_,_=ds[k];x=z.samples(X,F,E);x=x[N(x-c)<radius];v=ds[l][0];sets.append((k,l,c,x,ds[l][-1],v.min(0),v.max(0)))
def calc(r,g,t,ids=None):
 out=[]
 for j,(k,l,c,x,di,lo,hi)in enumerate(sets):
  if ids is not None:x=x[ids[j]]
  if j==0:xx=r.apply(x)+t
  elif j==1:xx=r.inv().apply(x-t)
  elif j==2:xx=g.apply(x-c)+c
  else:xx=g.inv().apply(x-c)+c
  lb=N(np.maximum(np.maximum(lo-xx,xx-hi),0));m=lb<.2;d=lb.copy();d[m]=z.dist(di,xx[m]);out.append(d)
 return out
out=[]
for p,a,ax in [(0,90,90),(20,120,-45),(40,90,90),(90,120,-45)]:
 row=next(x for x in data if x['mode']=='sourceRestArc60'and x['plane']==p and x['angle']==a);b=row['bones'];C=R.from_quat(b['clavicle']['q']);S0=R.from_quat(b['scapula']['q']);H=R.from_quat(b['humerus']['q'])*R.from_rotvec(shaft*np.deg2rad(ax));r0=C.inv()*S0;oldT=float(row['oldAcMarkerDisconnectionMm']);oldGH=np.array(b['humerus']['p'])/S-z.ac;stockAC=np.array(row['baseBones']['scapula']['p'])/S-z.ac
 def pose(v):
  Sc=R.from_rotvec(np.deg2rad(v[:3]))*S0;rr=C.inv()*Sc;gg=Sc.inv()*H;t=n*v[3];AC=stockAC+C.apply(t);GH=AC+Sc.apply(gh);return Sc,rr,gg,t,AC,GH
 def measure(v,ids=None):
  sc,r,g,t,AC,GH=pose(v);return calc(r,g,t,ids)
 def obj(v):
  sc,r,g,t,AC,GH=pose(v)
  return (v[:3]@v[:3])/100+.2*(v[3]-oldT)**2+.2*float(N(GH-oldGH)**2)/25
 v=np.r_[np.zeros(3),oldT];d0=measure(v);ids=[np.argsort(q)[:36]for q in d0]
 def con(v):return np.concatenate(measure(v,ids))-.04
 # Solve the full coupled constraints on adaptive samples.
 valid=False
 for j in range(10):
  sol=minimize(obj,v,method='SLSQP',constraints=[{'type':'ineq','fun':con}],bounds=[(-30,30)]*3+[(0,5)],options={'maxiter':100,'ftol':1e-9});v=sol.x;d=measure(v);mn=min(q.min()for q in d);print('iter',p,a,ax,j,sol.success,v.tolist(),mn,flush=True)
  if mn>=.04-1e-5:valid=True;break
  changed=False
  for k,q in enumerate(d):
   w=np.argsort(q)[:24];w=w[q[w]<.04001];old=len(ids[k]);ids[k]=np.unique(np.r_[ids[k],w]);changed|=len(ids[k])!=old
  if not changed:break
 Sc,r,g,t,AC,GH=pose(v);bones=json.loads(json.dumps(b));bones['scapula']['q']=Sc.as_quat().tolist();bones['scapula']['p']=((AC+z.ac)*S).tolist();bones['humerus']['q']=H.as_quat().tolist();bones['humerus']['p']=((GH+z.ac)*S).tolist()
 r={'plane':p,'angle':a,'axial':ax,'baseBones':b,'bones':bones,'manualHumeralOrientationPreserved':True,'scapularCorrectionDeg':float(N(v[:3])),'oldAcMarkerDisconnectionMm':float(v[3]),'GHshiftMm':float(N(GH-oldGH)),'baseMinDistances':[float(q.min())for q in d0],'candidateMinDistances':[float(q.min())for q in d],'marginPass':valid,'releaseReady':False};out.append(r);(O/'manual-coupling0800.json').write_text(json.dumps(out,indent=2));print('DONE',r,flush=True)
