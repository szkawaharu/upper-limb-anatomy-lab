"""Feasibility screen: nearest sampled clear weight interval per bad R7 major
vertex, exact original owner constraints and modeled near-scapula floor.
Global polynomial fit only, no determinant or contact certificate. Intervals
contain sampled clear points but may miss continuous obstacles or alternative
segments, so positive slack does not prove general impossibility."""
from pathlib import Path
import numpy as np,json,itertools
from scipy.optimize import linprog,brentq
D=Path('work0500/results')
src=Path('work0500/scap-common-chart0500.py').read_text();exec(compile(src[:src.index('fits=[];rows=[]')],'common chart source','exec'))
orb=json.load(open(O/'chart-orbit-feasibility0500.json'));rows=orb['rows'];off=sum(len(xs[i])for i in range(2));ids=np.array([r['id'] for r in rows])+off
rawlo=[];rawhi=[]
def unclip(v):
 if v==0:return -np.inf
 if v==1:return np.inf
 if v<.015:return brentq(lambda u:.015*(6*u**3-8*u**4+3*u**5)-v,0,1)*.015
 if v>.985:return 1-unclip(1-v)
 return v
for r in rows:
 w0=r['nearestSampledClearWeight'];s=next(q for q in r['sampledClearWeightSegments']if q[0]-1e-9<=w0<=q[1]+1e-9);rawlo.append(unclip(s[0]) if s[0]>0 else -np.inf);rawhi.append(unclip(s[1]) if s[1]<1 else np.inf)
rawlo=np.array(rawlo);rawhi=np.array(rawhi);out=[]
for degree in (3,4,5):
 terms=np.array([q for q in itertools.product(range(degree+1),repeat=3)if sum(q)<=degree]);A,G=evalmat(z,terms);n=len(terms);C0=np.r_[A[pin],A[soft]];lo0=np.r_[np.where(w[pin]==0,-np.inf,1.000001),.5*w[soft]];hi0=np.r_[np.where(w[pin]==0,-.000001,np.inf),np.full(len(soft),np.inf)]
 C=np.r_[C0,A[ids]];lo=np.r_[lo0,rawlo];hi=np.r_[hi0,rawhi];softmask=np.r_[np.zeros(len(C0)),np.ones(len(ids))];lin=np.isfinite(lo);hin=np.isfinite(hi);Aub=np.r_[np.c_[C[hin],-softmask[hin]],np.c_[-C[lin],-softmask[lin]]];B=np.r_[hi[hin],-lo[lin]]
 r=linprog(np.r_[np.zeros(n),1.],A_ub=Aub,b_ub=B,bounds=[(-5,5)]*n+[(0,None)],method='highs',options={'time_limit':35})
 o={'degree':degree,'success':bool(r.success),'message':r.message}
 if r.success:
  c=r.x[:-1];v=A@c;o.update(minimumMaximumRawWeightSlack=float(r.x[-1]),fitRawWeightOutsideIntervals=int(((v[ids]<rawlo-1e-7)|(v[ids]>rawhi+1e-7)).sum()),params=c.tolist(),terms=terms.tolist())
 out.append(o);print({k:v for k,v in o.items()if k not in ('params','terms')},flush=True)
(O/'chart-orbit-fit0500.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
