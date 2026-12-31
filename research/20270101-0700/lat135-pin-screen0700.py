"""Numerical necessary source owner screen at actual 135° rig for both
original hypotheses. Test common Lipschitz/monotone reference directions,
and separate group local row equations; no source reassignment,
material feasibility, contact, or release claim."""
import importlib.util,numpy as np,json,sys,itertools
from pathlib import Path
from scipy.spatial.transform import Rotation
sp=importlib.util.spec_from_file_location('mat','research/20261231-1000/component-material1000.py');mat=importlib.util.module_from_spec(sp);sp.loader.exec_module(mat);p=mat.p;g=p.g
orig=g.grp.copy();rig=g.rigs[135];rvec=Rotation.from_quat(rig['humerus']['q']).as_rotvec()
rows=[]
def pairs(mode,c):
 si=(g.owners!=1)if mode=='slide'else np.ones(len(g.ids),bool)
 if c is not None:si&=orig[g.ids]==c
 I=g.ids[si];po=g.owners[si];a=g.X[I];b=a.copy()
 for k in [1,2]:b[po==k]=g.transform(a[po==k],k,rig)
 i,j=np.triu_indices(len(a),1);x=a[i]-a[j];y=b[i]-b[j];dd=np.sum(x*x,1);valid=dd>1e-16;x=x[valid];y=y[valid];dd=dd[valid];rat=np.sqrt((y*y).sum(1)/dd);S=[]
 for t in np.arange(0,1.000001,.025):
  R=Rotation.from_rotvec(rvec*t).as_matrix();r=np.sum((x@R.T)*y,1)/dd;S.append(dict(frac=float(t),min=float(r.min()),neg=int((r<=0).sum())))
 best=max(S,key=lambda q:q['min'])
 q=dict(mode=mode,component=c,owners=len(I),pairs=len(dd),maxRatio=float(rat.max()),over2=int((rat>2).sum()),minRatio=float(rat.min()),bestReference=best,scan=S);print(mode,c,'pairs',len(dd),'max ratio',q['maxRatio'],'over2',q['over2'],'monotone',best,flush=True);return q
for mode in ['fixed','slide']:
 for c in [None,0,7,8]:rows.append(pairs(mode,c))
charts=[]
for c in [None,0,7,8]:
 g.grp=np.zeros_like(orig)if c is None else orig.copy()
 for h,phase in [(16,(0,0,0)),(12,(0,0,0)),(12,(0,1,1)),(8,(0,0,1))]:
  for mode in ['fixed','slide']:
   if c==0 and mode=='slide':continue
   g0=0 if c is None else c
   lo,n,node,ix,pin,po,support,V,d,info=p.constraint(g0,mode,h,phase,135)
   q=dict(component=c,mode=mode,h=h,phase=phase,**info);charts.append(q)
   print('chart',c,mode,h,phase,'res',info['targetResidualMm'],'mandatory',info['mandatoryMinRatio'],info['mandatoryMaxRatio'],flush=True)
g.grp=orig
Path('../grid0700/lat135-pin-screen0700.json').write_text(json.dumps(dict(scope=__doc__,angle=135,pairScreens=rows,chartScreens=charts,releaseReady=False),indent=2))
