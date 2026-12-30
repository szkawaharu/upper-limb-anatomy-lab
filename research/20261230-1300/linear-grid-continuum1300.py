"""Exact integer Bernstein determinant certificate on linear interpolation
between neutral and first low-angle grid coefficients. Exact material
band and displacement-injection conditions throughout this mathematical
path; not equality to nonlinear actual bone poses at intervening angles."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys
D=Path('../../work1300/results');mode=sys.argv[1];g0=np.load(f'../../work1230/results/constrained-neighbor-{mode}-8-0.2-300-0.49-0.171200.npz');g1=np.load(D/f'low-{mode}-0.25-0.081300.npz');W0=g0['mapped'];W1=g1['mapped'];assert W0.shape==W1.shape and np.array_equal(g0['origin'],g1['origin'])and float(g0['step'])==float(g1['step']);h=int(g0['step']);n=tuple(g0['sourceShape']);H=lambda b:hashlib.sha256(b).hexdigest()
A=W0.reshape(-1,3);B=W1.reshape(-1,3);r0=[float(x).as_integer_ratio()for x in A.ravel()];r1=[float(x).as_integer_ratio()for x in B.ravel()];den=max(max(b for a,b in r0),max(b for a,b in r1))
def vals(r):return [[r[3*i+j][0]*(den//r[3*i+j][1])for j in range(3)]for i in range(len(A))]
a,b=vals(r0),vals(r1);K=den*h;K2=K*K;K3=K2*K;strides=[n[1]*n[2],n[2],1];idx=np.arange(len(A)).reshape(*n)[:-1,:-1,:-1].ravel()
def det(M):
 a,b,c=M;return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def pd(M):return M[0][0]>0 and M[0][0]*M[1][1]-M[0][1]*M[1][0]>0 and det(M)>0
def gram(C):return [[sum(C[i][k]*C[j][k]for k in range(3))for j in range(3)]for i in range(3)]
rows=[]
# Use exact sigma_min > .58 (29/50), sigma_max <1.5 (3/2) at
# neutral and exact ||Delta||F < .08 (2/25). This implies all
# singular values strictly between .5 and 1.58 throughout path.
for order in itertools.permutations(range(3)):
 lo=3*K3*100;hi=0;vol=inj=direction=0;deltaMax=0
 for i in idx:
  i=int(i);C0=[None]*3;C1=[None]*3
  for ax in order:
   j=i+strides[ax];C0[ax]=[a[j][k]-a[i][k]for k in range(3)];C1[ax]=[b[j][k]-b[i][k]for k in range(3)];i=j
  d0=det(C0);d3=det(C1);d1=sum(det([C1[j]if j==k else C0[j]for j in range(3)])for k in range(3));d2=sum(det([C0[j]if j==k else C1[j]for j in range(3)])for k in range(3))
  bern=[3*d0,d1,d2,3*d3];lo=min(lo,min(bern));hi=max(hi,max(bern));vol+=2*min(bern)<3*K3 or max(bern)>6*K3
  for C in (C0,C1):inj+=sum((C[j][k]-(K if j==k else 0))**2 for j in range(3)for k in range(3))>=K2
  G=gram(C0);d=sum((C1[j][k]-C0[j][k])**2 for j in range(3)for k in range(3));deltaMax=max(deltaMax,d)
  # .58 minimum and 1.5 maximum at initial map plus .08 delta bound.
  direction+=not (pd([[2500*G[i][j]-(841*K2 if i==j else 0)for j in range(3)]for i in range(3)])and pd([[(9*K2 if i==j else 0)-4*G[i][j]for j in range(3)]for i in range(3)])and 625*d<4*K2)
 row={'permutation':order,'tets':len(idx),'bernsteinMin':lo/(3*K3),'bernsteinMax':hi/(3*K3),'volumeBoundFailures':int(vol),'endpointInjectionBoundFailures':int(inj),'directionBoundFailures':int(direction),'maximumDeltaFrobenius':(deltaMax/K2)**.5};rows.append(row);print(row,flush=True)
res={'scope':__doc__,'mode':mode,'neutralGridSHA':H(W0.tobytes()),'endpointGridSHA':H(W1.tobytes()),'rows':rows,'allMaterialInterpolationBounds':not any(r[k]for r in rows for k in ['volumeBoundFailures','endpointInjectionBoundFailures','directionBoundFailures']),'releaseReady':False};(D/f'linear-grid-{mode}-continuum1300.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
