"""Nearest available sampled all-angle bone-clear interval per affected
coupled deltoid source vertex, global polynomial feasibility screen with
exact owner/motion guide and bounded coefficients. No shape, determinant
or complete joint clearance proof; other intervals/basis may work."""
from pathlib import Path
import numpy as np,json,itertools
from scipy.optimize import linprog,brentq
src=Path('work0600/deltoid-coupled0600.py').read_text();exec(compile(src[:src.index('base=[]')],'coupled-source','exec'))
d=json.load(open(O/'deltoid-coupled-orbits0600.json'));rows=[r for r in d['perVertex']if r['sharedSegments']];ids=np.array([r['id']for r in rows],int);r0=json.load(open(O/'deltcoupled4-det.json'));t0=np.array([r['currentWeight']for r in rows]);lo=[];hi=[]
def unclip(v,low):
 if v==0:return -np.inf if low else 0.
 if v==1:return 1. if low else np.inf
 if v<.015:return brentq(lambda u:.015*(6*u**3-8*u**4+3*u**5)-v,0,1)*.015
 if v>.985:return 1-unclip(1-v,not low)
 return v
for r in rows:
 v=r['nearestClear'];seg=next(q for q in r['sharedSegments']if q[0]-1e-9<=v<=q[1]+1e-9);lo.append(unclip(seg[0],True));hi.append(unclip(seg[1],False))
lo=np.array(lo);hi=np.array(hi);# restore exact stock-inferred soft target used by coupled4
gg=np.linspace(0,1,81);L=np.zeros((len(X),len(gg)))
for i,t in enumerate(gg):
 for a in angles:
  Y,_=pose(np.full(len(X),t),a);L[:,i]+=np.sum((Y-stock[a].astype(float)/S)**2,1)
target=gg[np.argmin(L,axis=1)];target[pin]=w[pin];out=[]
for degree in (3,4,5):
 terms=np.array([q for q in itertools.product(range(degree+1),repeat=3)if sum(q)<=degree]);A,G=basis(z,terms);n=len(terms);C0=np.r_[A[pin],A[softA],A[softB]];lo0=np.r_[np.where(w[pin]==0,-np.inf,1.000001),np.full(len(softA),-np.inf),np.maximum(.8*w[softB],target[softB]-.14)];hi0=np.r_[np.where(w[pin]==0,-.000001,np.inf),np.minimum(.6,w[softA]*2+.08),np.full(len(softB),np.inf)]
 C=np.r_[C0,A[ids]];low=np.r_[lo0,lo];high=np.r_[hi0,hi];soft=np.r_[np.zeros(len(C0)),np.ones(len(ids))];l=np.isfinite(low);h=np.isfinite(high)
 res=linprog(np.r_[np.zeros(n),1.],A_ub=np.r_[np.c_[C[h],-soft[h]],np.c_[-C[l],-soft[l]]],b_ub=np.r_[high[h],-low[l]],bounds=[(-6,6)]*n+[(0,None)],method='highs',options={'time_limit':45})
 row={'degree':degree,'success':bool(res.success),'message':res.message}
 if res.success:
  v=A@res.x[:-1];row.update(minMaxRawWeightSlack=float(res.x[-1]),outsideIntervals=int(((v[ids]<lo-1e-7)|(v[ids]>hi+1e-7)).sum()),params=res.x[:-1].tolist(),terms=terms.tolist())
 out.append(row);print({k:v for k,v in row.items()if k not in ('params','terms')},flush=True)
(O/'deltcoupled-orbit-lp0600.json').write_text(json.dumps({'scope':'Nearest sampled interval LP screen for coupled deltoid, exact owner and soft guide only, not joint contact or mathematical impossibility.','rows':out,'releaseReady':False},indent=2))
