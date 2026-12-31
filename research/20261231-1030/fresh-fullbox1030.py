"""Independent full-box ADMM material fit with retained fixed owner rows.
Used only as an optimizer initialization, not an accepted whole candidate."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
def seed(m,ch,iters=800):
 g=m.g;h=m.h;N=ch.N;ia,ib=g.tetra_edges(ch.n);K=g.graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();mu=2e-5;fac=splu(K+diags(np.full(N,mu)))
 V=ch.V;sp=ch.support;d=ch.d;Ct=np.zeros((N,len(V)));Ct[sp]=V.T;P0=fac.solve(Ct);Sch=V@P0[sp];c=cho_factor((Sch+Sch.T)*.5)
 def solve(rhs,target):
  z=fac.solve(rhs);return z+P0@cho_solve(c,target-V@z[sp])
 ref=ch.ref;Y0=ref+solve(np.zeros_like(ref),d-V@ref[sp]);Y=Y0.copy();dual=np.zeros((len(ia),3,3));surf=np.ones(len(ia),bool);best=None
 for it in range(1,iters+1):
  A=g.J(Y,ia,ib,h);C=m.mat.area.proj(A+dual);target=(C-dual).transpose(0,2,1).reshape(-1,3)*h
  rhs=np.stack([np.bincount(bb,weights=target[:,k],minlength=N)-np.bincount(aa,weights=target[:,k],minlength=N)for k in range(3)],1)
  Y=solve(rhs+mu*Y0,d);A=g.J(Y,ia,ib,h);dual+=A-C
  if it%5==0:
   met=m.mat.metrics(A,surf);score=(met['negativeDetTets'],met['badTets'],met['sumViolationSquared'])
   if best is None or score<best[0]:best=(score,Y.copy(),it)
   if met['badTets']==0 and min(met['minSingular'],met['minDet'],met['boundaryMinPlaneArea'])>=.505 and max(met['maxSingular'],met['maxDet'],met['boundaryMaxPlaneArea'])<=1.995:best=(score,Y.copy(),it);break
 print('fresh-full-box',ch.c,best[0],best[2],flush=True)
 return ch.project(best[1])
