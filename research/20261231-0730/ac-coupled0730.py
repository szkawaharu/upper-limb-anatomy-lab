"""Fixed source pivots SC–AC–GH; test paired clavicle and scapula correction
without disconnecting humerus or changing requested arm orientation. All
rotations fitted to source mesh and prior pose, not clinical evidence."""
import importlib.util
spec=importlib.util.spec_from_file_location("source","work0730/ac-source0730.py");z=importlib.util.module_from_spec(spec);spec.loader.exec_module(z)
import numpy as np,json
from scipy.spatial.transform import Rotation as R
from scipy.optimize import minimize
from pathlib import Path
O=z.O; S=z.S;grid=json.loads((O/'rig-grid0730.json').read_text());f=grid['fixture'];L={k:np.array(v)/S-z.ac for k,v in f['landmarks'].items()}
sc=L['SC'];gh=L['GH']; ac=L['AC']; assert np.linalg.norm(ac)<1e-6
ds={k:z.part(k)for k in ['scapula','clavicle','humerus']};N=lambda x:np.linalg.norm(x,axis=-1)
# Use uniform surface area quadrature, not density-biased mesh vertices.
def quadrature(k):
 X,F,*_=ds[k];T=X[F];q=T.mean(1);area=N(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]))/2;mask=area>0
 return q[mask],area[mask]/area[mask].sum()
cl,cw=quadrature('clavicle');ss,sw=quadrature('scapula')
# use contact samples exactly as existing rig. Profile smooth interpolation
# via the same shape-preserving Hermite (zero endpoint slopes).
from scipy.interpolate import CubicHermiteSpline
params=f['contact']['surface']['rows'];ys=np.array([r['y']for r in params]);fs=np.array([r['c']+r['r']for r in params]);d=np.diff(fs,axis=0)/np.diff(ys)[:,None];m=np.zeros_like(fs);m[1:-1]=np.divide(2*d[:-1]*d[1:],d[:-1]+d[1:],out=np.zeros_like(d[:-1]),where=(d[:-1]*d[1:]>0));spl=CubicHermiteSpline(ys,fs,m,axis=0)
samples=np.array(f['contact']['points'])/S-z.ac
def profile(w):
 p=(w+z.ac)*S;y=np.clip(p[:,1],ys[0],ys[-1]);q=spl(y);v=p[:,[0,2]]-q[:,:2];ratio=N(v/q[:,2:]);return np.where(ratio>1e-9,N(v)*(1-1/np.maximum(ratio,1e-12)),-q[:,2:].min(1))/S
def calc(b,r,mode='fixed-clavicle'):
 qC=R.from_quat(b['clavicle']['q']);qS=R.from_quat(b['scapula']['q']);qH=R.from_quat(b['humerus']['q']);ac0=np.array(b['scapula']['p'])/S-z.ac;g0=np.array(b['humerus']['p'])/S-z.ac
 # Existing source fixed pivot. Candidate AC offset is rigid SC->AC.
 if mode=='fixed-clavicle':C=qC
 elif mode=='fixed-scapula':C=qS*r.inv()
 else:
  w=float(mode)
  # two barycentric area quadratures and joint endpoints. Add a normalized
  # weight on GH & AC, equal to one quarter surface mean.
  # qC maps all points relative to fixed SC.
  src=np.concatenate([cl-sc, r.apply(ss)+(-sc), [(-sc),r.apply(gh)-sc]])
  dst=np.concatenate([qC.apply(cl-sc), qS.apply(ss)+ac0-sc, [ac0-sc,g0-sc]])
  weights=np.r_[cw*w,sw, .25,.25]
  cross=(dst*weights[:,None]).T@src
  U,s,V=np.linalg.svd(cross);A=U@np.diag([1,1,np.linalg.det(U@V)])@V;C=R.from_matrix(A)
 Srot=C*r;newAC=sc+C.apply(-sc);newGH=newAC+Srot.apply(gh)
 clav_new=sc+C.apply(cl-sc);clav_old=sc+qC.apply(cl-sc)
 scap_new=newAC+Srot.apply(ss);scap_old=ac0+qS.apply(ss)
 prof_old=profile(ac0+qS.apply(samples));prof_new=profile(newAC+Srot.apply(samples));prof_rest=profile(samples)
 # actual qH orientation retained, joint center follows scapula
 q={'clavicle':{'q':C.as_quat().tolist(),'p':b['clavicle']['p'],'rest':b['clavicle']['rest']},'scapula':{'q':Srot.as_quat().tolist(),'p':((newAC+z.ac)*z.S).tolist(),'rest':b['scapula']['rest']},'humerus':{'q':qH.as_quat().tolist(),'p':((newGH+z.ac)*z.S).tolist(),'rest':b['humerus']['rest']}}
 return {'mode':mode,'bones':q,'clavicleCorrectionDeg':float((C*qC.inv()).magnitude()*180/np.pi),'scapulaCorrectionDeg':float((Srot*qS.inv()).magnitude()*180/np.pi),'ACshiftMm':float(N(newAC-ac0)),'GHshiftMm':float(N(newGH-g0)),'clavicleSurfaceRmsMm':float(np.sqrt(np.dot(cw,N(clav_new-clav_old)**2))),'scapulaSurfaceRmsMm':float(np.sqrt(np.dot(sw,N(scap_new-scap_old)**2))),'STproxyBaseMin':float(prof_old.min()),'STproxyCandidateMin':float(prof_new.min()),'STproxySourceMin':float(prof_rest.min()),'STproxyWorseFromSourceRmsMm':[float(np.sqrt(np.mean((pr-prof_rest)**2)))for pr in (prof_old,prof_new)],'STproxyNewPenetration':int(np.sum((prof_old>=0)&(prof_new<0))),'ACconnectionMm':float(N(sc+C.apply(-sc)-newAC)),'GHconnectionMm':float(N(newAC+Srot.apply(gh)-newGH)),'humerusOrientationChangeDeg':0.}
out=[]
for p in [0,40,90]:
 data=json.loads((O/f'ac-closest-p{p}.json').read_text())
 for u in data:
  a=u['angle'];b=next(v['bones']for v in grid['rows']if v['plane']==p and v['angle']==a)
  r=R.from_quat(u['q'])
  variants=[calc(b,r,m)for m in ['fixed-clavicle','fixed-scapula',.1,1.,10.]]
  out.append({'plane':p,'angle':a,'baseBones':b,'relativeCorrectionDeg':u['correctionDeg'],'variants':variants})
  if a in [60,90,135]:print(p,a,[(v['mode'],round(v['clavicleCorrectionDeg'],2),round(v['scapulaCorrectionDeg'],2),round(v['ACshiftMm'],2),round(v['GHshiftMm'],2),round(v['STproxyCandidateMin'],2),v['STproxyNewPenetration'])for v in variants],flush=True)
(O/'ac-coupled0730.json').write_text(json.dumps(out,separators=(',',':')))
