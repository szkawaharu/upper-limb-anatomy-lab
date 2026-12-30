"""Coupled fixed SC/AC/GH anchors, preserve humeral world direction, solve
AC and GH distance constraints jointly. Source atlas numerical diagnostic.
No clinical range or production approval."""
import importlib.util
spec=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(spec);spec.loader.exec_module(z)
import numpy as np,json,sys,time
from scipy.spatial.transform import Rotation as R
from scipy.optimize import minimize
O=z.O;S=z.S;N=lambda v:np.linalg.norm(v,axis=-1);grid=json.loads((O/'rig-grid0730.json').read_text());f=grid['fixture'];L={k:np.array(v)/z.S-z.ac for k,v in f['landmarks'].items()};sc=L['SC'];gh=L['GH'];ds={k:z.part(k)for k in ['scapula','clavicle','humerus']}
coupled=json.loads((O/'ac-coupled0730.json').read_text())
def samples(k,l,center,radius):
 X,F,E,_,_=ds[k];x=z.samples(X,F,E);x=x[N(x-center)<radius];di=ds[l][-1];src=z.dist(di,x);return x,src,di
sets=[]
for k,l,c,rad in [('scapula','clavicle',np.zeros(3),32),('clavicle','scapula',np.zeros(3),32),('humerus','scapula',gh,60),('scapula','humerus',gh,60)]:
 x,src,di=samples(k,l,c,rad);m=src<(9 if rad==32 else 40);sets.append((k,l,c,x[m],src[m],di));print(k,l,len(x[m]),flush=True)
def solve(p,a,weight,margin=.04):
 row=next(v for v in coupled if v['angle']==a and v['plane']==p);b=row['baseBones'];oldC=R.from_quat(b['clavicle']['q']);oldS=R.from_quat(b['scapula']['q']);H=R.from_quat(b['humerus']['q']);oldR=oldC.inv()*oldS;oldAC=np.array(b['scapula']['p'])/z.S-z.ac;oldGH=np.array(b['humerus']['p'])/z.S-z.ac
 # qC = qS r^-1; SC fixed; AC/GH from the unchanged rest pivots.
 def pose(v):
  r=R.from_rotvec(np.deg2rad(v[:3]))*oldR
  S=R.from_rotvec(np.deg2rad(v[3:]))*oldS
  C=S*r.inv();AC=sc+C.apply(-sc);GH=AC+S.apply(gh);return r,S,C,AC,GH
 def measure(v,ids=None):
  r,S,C,AC,GH=pose(v);g=S.inv()*H
  rotations=(r,r.inv(),g,g.inv())
  out=[]
  for j,((k,l,c,x,src,di),rot) in enumerate(zip(sets,rotations)):
   if ids is not None:x=x[ids[j]]
   xx=rot.apply(x-c)+c
   lo=ds[l][0].min(0);hi=ds[l][0].max(0);lb=N(np.maximum(np.maximum(lo-xx,xx-hi),0));m=lb<.08
   dd=lb.copy();dd[m]=z.dist(di,xx[m]);out.append(dd)
  return out
 def obj(v):
  r,S,C,AC,GH=pose(v);cc=np.rad2deg((C*oldC.inv()).as_rotvec());ss=v[3:]
  # fixed units explicitly shown, not a clinical objective. Higher weight
  # tests relative feasibility of keeping glenohumeral world center close.
  return (np.dot(cc,cc)+np.dot(ss,ss)+.28*np.dot(v[:3],v[:3]))/100 + weight*np.dot(GH-oldGH,GH-oldGH)/25 + .15*np.dot(AC-oldAC,AC-oldAC)/25
 c=next(v for v in row['variants']if v['mode']==1.)['bones'];r=R.from_quat(c['clavicle']['q']).inv()*R.from_quat(c['scapula']['q']);S0=R.from_quat(c['scapula']['q'])
 v=np.rad2deg(np.r_[(r*oldR.inv()).as_rotvec(),(S0*oldS.inv()).as_rotvec()])
 oldD=measure(np.zeros(6));ini=measure(v);ids=[np.unique(np.r_[np.argsort(d)[:32],np.argsort(e)[:32]])for d,e in zip(oldD,ini)]
 def cons(v):return np.concatenate(measure(v,ids))-margin
 valid=[];i=0
 for i in range(15):
  sol=minimize(obj,v,method='SLSQP',constraints=[{'type':'ineq','fun':cons}],bounds=[(-45,45)]*6,options={'maxiter':80,'ftol':1e-9})
  v=sol.x;d=measure(v);mind=min(q.min()for q in d);r,S,C,AC,GH=pose(v)
  print('iter',p,a,weight,i,sol.success,round(mind,4),round(float(N(GH-oldGH)),3),round(float(N(v)),3),[round(float(q.min()),4)for q in d],[len(q)for q in ids],flush=True)
  if mind>=margin-1e-5:valid.append((obj(v),v.copy(),d));break
  changed=False
  for j,q in enumerate(d):
   ix=np.argsort(q)[:32];ix=ix[q[ix]<margin+1e-5];old=len(ids[j]);ids[j]=np.unique(np.r_[ids[j],ix]);changed|=old!=len(ids[j])
  if not changed:break
 if valid:_,v,d=min(valid,key=lambda x:x[0])
 r,S,C,AC,GH=pose(v)
 bones={'clavicle':{'q':C.as_quat().tolist(),'p':b['clavicle']['p'],'rest':b['clavicle']['rest']},'scapula':{'q':S.as_quat().tolist(),'p':((AC+z.ac)*z.S).tolist(),'rest':b['scapula']['rest']},'humerus':{'q':H.as_quat().tolist(),'p':((GH+z.ac)*z.S).tolist(),'rest':b['humerus']['rest']}}
 return {'plane':p,'angle':a,'weightGH':weight,'sampleMarginMm':margin,'marginPass':bool(valid),'correctionACDeg':float(N(v[:3])),'correctionScapulaDeg':float(N(v[3:])),'correctionClavicleDeg':float(np.rad2deg((C*oldC.inv()).magnitude())),'GHshiftMm':float(N(GH-oldGH)),'ACshiftMm':float(N(AC-oldAC)),'baseBones':b,'bones':bones,'oldMinDistances':[float(q.min())for q in oldD],'newMinDistances':[float(q.min())for q in d],'iterations':i+1,'releaseReady':False}
if __name__=='__main__':
 p,a=map(int,sys.argv[1:3]);weights=[float(v)for v in sys.argv[3:]] or [0.25,1,4,16,64];out=[]
 for w in weights:
  t=time.time();r=solve(p,a,w);out.append(r);(O/f'ac-gh-p{p}-a{a}.json').write_text(json.dumps(out,indent=2));print('DONE',p,a,w,r['marginPass'],r['GHshiftMm'],r['correctionACDeg'],time.time()-t,flush=True)
