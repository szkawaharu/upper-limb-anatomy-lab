"""Research-only compressible neo-Hookean numerical homotopy with positive-J barrier continuation.
Exact source proxy masks; no clinical material parameter claim, no release."""
import json,time,hashlib,numpy as np
from pathlib import Path as P
from scipy.optimize import minimize
from scipy.sparse.linalg import splu
D=P('recovery1229-0730')
src=(D/'cuff_material_solve0730.py').read_text();exec(compile(src[:src.index('def solve(e,beta,limit):')],'geometry/energy source','exec'))
# jac from det(F), compute cofactor without matrix inversion to keep a smooth penalty below barrier.
mu=1.;bulk=100.;jfloor=.15;beta=.004;soft=beta*weights
# Numerical conditioning: displacement in diagonal stiffness units. Pin positions never variables.
pre=np.sqrt(np.maximum(K.diagonal()[free]*(mu+bulk*.06)+soft[free],1e-6));H=splu(K[free][:,free].tocsc());Kp=K[free][:,Pin].tocsr()
target,rigid=setup(0)
desired=W.copy();desired[sourceToTet]=target
def phi(J):
 # q(J) = -mu*logJ + bulk/2*(logJ)^2 ; C2 Taylor extension below jfloor.
 c=np.maximum(J,jfloor);l=np.log(c);p=-mu*l+bulk*.5*l*l;pd=(-mu+bulk*l)/c;pdd=(mu+bulk-bulk*l)/(c*c)
 low=J<jfloor;d=J[low]-jfloor;p[low]+=pd[low]*d+.5*pdd[low]*d*d;pd[low]+=pdd[low]*d
 return p,pd
X=W.copy();a=0.;logs=[];t0=time.monotonic()
for a in np.linspace(.1,1.,10):
 pg=rigid(a) if a<1-1e-10 else target[pin]
 prev=X.copy();delta=pg-X[Pin];X[free]+=H.solve(-Kp@delta);X[Pin]=pg;goal=W+a*(desired-W);goal[Pin]=pg
 base=X.copy()
 def fun(u):
  Y=base.copy();Y[free]+=u.reshape(-1,3)/pre[:,None]
  A=deform(Y);J=np.linalg.det(A);p,pd=phi(J);err=Y-goal
  energy=float(np.sum(vol*(mu*.5*((A*A).sum((1,2))-3)+p))+.5*np.sum(soft*norm(err)**2))
  # cofactor matrix C[:,i] derivative determinant w.r.t. column i.
  C=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2)
  P0=mu*A+pd[:,None,None]*C;g=np.zeros_like(W);tmp=np.einsum('tij,tkj->tki',P0,G)*vol[:,None,None];np.add.at(g,E.ravel(),tmp.reshape(-1,3));g+=soft[:,None]*err
  return energy,(g[free]/pre[:,None]).ravel()
 # Gradient check on deterministic random direction at first target.
 u=np.zeros(len(free)*3)
 if a<.11:
  v=np.random.default_rng(73).normal(size=u.shape);v/=np.linalg.norm(v);f,g=fun(u);h=1e-4;fd=(fun(u+h*v)[0]-fun(u-h*v)[0])/(2*h)
  assert abs(fd-g@v)<1e-3*max(1,abs(fd));print('gradient',fd,float(g@v),flush=True)
 res=minimize(fun,u,method='L-BFGS-B',jac=True,options={'maxiter':180 if a<1 else 400,'ftol':1e-10,'gtol':1e-5,'maxls':25,'maxcor':16})
 X=base.copy();X[free]+=res.x.reshape(-1,3)/pre[:,None];assert np.array_equal(X[Pin],pg)
 r=stat(X);logs.append({'a':float(a),'iterations':int(res.nit),'converged':bool(res.success),'status':str(res.message),'energy':float(res.fun),'gradientInf':float(np.max(abs(res.jac))),'metrics':r,'elapsedSec':time.monotonic()-t0});print(json.dumps(logs[-1]),flush=True)
 (D/'neo-hookean-progress.json').write_text(json.dumps({'scope':__doc__,'rows':logs,'releaseReady':False},indent=2))
Y=(X[sourceToTet]*s).astype('<f4');Y[pin]=(target[pin]*s).astype('<f4');X[sourceToTet]=Y.astype(float)/s;assert np.array_equal(Y[pin],(target[pin]*s).astype('<f4'))
Y.tofile(D/'0-minor-neo-hookean.f32');np.savez_compressed(D/'0-minor-neo-hookean-nodes.npz',nodesMm=X)
r={'scope':'neo-Hookean numerical homotopy with fixed source-proxy positions','rows':logs,'final':stat(X),'surfaceSHA':hashlib.sha256(Y.tobytes()).hexdigest(),'nodeSHA':hashlib.sha256((D/'0-minor-neo-hookean-nodes.npz').read_bytes()).hexdigest(),'exactPins':int(pin.sum()),'releaseReady':False}
(D/'neo-hookean-result.json').write_text(json.dumps(r,indent=2));print('FINAL',json.dumps(r['final']),flush=True)
