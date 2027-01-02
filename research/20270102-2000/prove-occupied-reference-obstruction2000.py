"""Exact obstruction for a single strong-monotone reference on the
occupied-cross-section-preserving common chart. Relax rotation to any
matrix whose entries lie in [-1,1], and use a rational non-negative
combination of fixed anchor-pair inequalities to bound its achievable
monotonicity. A bound <.005 excludes every proper rotation under these
boundary constraints, not every possible anatomical deformation.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,sys,time
from scipy.optimize import linprog
O=Path('../grid2000');p=O/'phase1-occupied-boundary-exact2000.json.gz';q=json.loads(gzip.decompress(p.read_bytes()));lo=tuple(Q(v)for v in q['lo']);h=Q(q['h']);n=tuple(q['n']);F={int(i):tuple(Q(v)for v in y)for i,a,y in q['forms']if not a};ids=sorted(F)
X=[tuple(lo[k]+h*int(v)for k,v in enumerate(np.unravel_index(i,n)))for i in ids]+[tuple(Q(v)for v in p)for p,y in q['eq']]
Y=[F[i]for i in ids]+[tuple(Q(v)for v in y)for p,y in q['eq']]
xn=np.array([[float(v)for v in a]for a in X]);yn=np.array([[float(v)for v in a]for a in Y]);i,j=np.triu_indices(len(X),1);xx=xn[i]-xn[j];yy=yn[i]-yn[j];d=np.sum(xx*xx,1);sel=d>1e-18;i=i[sel];j=j[sel];xx=xx[sel];yy=yy[sel];d=np.sqrt(d[sel]);xx/=d[:,None];yy/=d[:,None]
def rows(k):return np.c_[(-yy[k,:,None]*xx[k,None,:]).reshape(-1,9),np.ones(len(k))]
def values(M):return np.sum((xx@M.T)*yy,axis=1)
selected=np.unique(np.linspace(0,len(i)-1,200,dtype=int));history=[];ts=time.time()
for it in range(20):
 sol=linprog(np.r_[np.zeros(9),-1.],A_ub=rows(selected),b_ub=np.zeros(len(selected)),bounds=[(-1,1)]*9+[(None,None)],method='highs');assert sol.success
 v=values(sol.x[:9].reshape(3,3));r=dict(iteration=it,pairCuts=len(selected),relaxedUpper=float(sol.x[-1]),allPairMin=float(v.min()));history.append(r);print(r,flush=True)
 if sol.x[-1]<.005-1e-6 or v.min()>=sol.x[-1]-1e-8:break
 selected=np.union1d(selected,np.argpartition(v,120)[:120])
# Each positive lambda is converted to a nonnegative exact dyadic rational.
# The coefficients of the fixed anchor chord pairs are exact rationals.
lam=-sol.ineqlin.marginals;use=np.flatnonzero(lam>1e-10);coeff=[Q(0)]*9;total=Q(0);witness=[]
for idx in use:
 k=selected[idx];a,b=int(i[k]),int(j[k]);dx=[u-v for u,v in zip(X[a],X[b])];dy=[u-v for u,v in zip(Y[a],Y[b])];den=sum(x*x for x in dx);assert den>0;w=Q(float(lam[idx]));assert w>0;total+=w
 v=[dy[u]*dx[v]/den for u in range(3)for v in range(3)];coeff=[x+w*y for x,y in zip(coeff,v)];witness.append(dict(a=a,b=b,weight=str(w),sourceA=[str(v)for v in X[a]],sourceB=[str(v)for v in X[b]],targetA=[str(v)for v in Y[a]],targetB=[str(v)for v in Y[b]]))
assert total>0
upper=sum(abs(x)for x in coeff)/total
r=dict(scope=__doc__,anchorCount=len(X),distinctPairCount=len(i),lpHistory=history,relaxedUpper=float(sol.x[-1]),exactWeightedBoxUpper=str(upper),numericUpper=float(upper),requiredMonotone='1/200',provesNoSingleRotation=upper<Q(1,200),dualWeightSum=str(total),dualCoefficientSum=[str(v)for v in coeff],witness=witness,seconds=time.time()-ts,releaseReady=False)
print({k:v for k,v in r.items()if k not in ['witness','dualCoefficientSum','lpHistory']},flush=True);(O/'occupied-reference-obstruction2000.json').write_text(json.dumps(r,indent=2)+'\n')
