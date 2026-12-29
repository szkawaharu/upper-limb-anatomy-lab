"""Conservative positive material determinant guard and static numerical optimizer.
For an affine coordinate update, det(F+t*dF) is a cubic. Bernstein subdivision
certifies a strictly positive lower bound over the entire straight numerical
step, not just its endpoints. It is not proof along a physical joint motion.
No quality-band threshold is changed; final shape/volume and other checks remain.
"""
import numpy as np
from types import SimpleNamespace
EPS=1e-6
def dot(a,b):return np.einsum('ni,ni->n',a,b)
def determinant_coefficients(A,B):
 a,b,c=A[:,:,0],A[:,:,1],A[:,:,2];u,v,w=B[:,:,0],B[:,:,1],B[:,:,2]
 return np.stack([dot(a,np.cross(b,c)),dot(u,np.cross(b,c))+dot(a,np.cross(v,c))+dot(a,np.cross(b,w)),
  dot(a,np.cross(v,w))+dot(u,np.cross(b,w))+dot(u,np.cross(v,c)),dot(u,np.cross(v,w))],axis=1)
def bernstein(coeff,t):
 a,b,c,d=coeff.T;tt=t*t
 return np.stack([a,a+b*t/3.,a+2.*b*t/3.+c*tt/3.,a+b*t+c*tt+d*tt*t],axis=1)
def _positive_bern(B,eps,depth):
 if not len(B):return True
 if not np.isfinite(B).all() or (B[:,[0,3]]<=eps).any():return False
 B=B[(B.min(1)<=eps)]
 if not len(B):return True
 if depth<=0:return False
 p=(B[:,:-1]+B[:,1:])*.5;q=(p[:,:-1]+p[:,1:])*.5;r=(q[:,0]+q[:,1])*.5
 if (r<=eps).any():return False
 left=np.c_[B[:,0],p[:,0],q[:,0],r];right=np.c_[r,q[:,1],p[:,2],B[:,3]]
 return _positive_bern(left,eps,depth-1) and _positive_bern(right,eps,depth-1)
def positive_segment(coeff,t=1.,eps=EPS,depth=9):
 if not np.isfinite(coeff).all() or t<0:return False
 return _positive_bern(bernstein(coeff,t),eps,depth)
def max_step(coeff,eps=EPS):
 if positive_segment(coeff,1.,eps):return 1.,0
 hi=1.;lo=0.;a=.5;n=1
 for _ in range(32):
  n+=1
  if positive_segment(coeff,a,eps):lo=a;break
  hi=a;a*=.5
 if lo<=0:return 0.,n
 for _ in range(5):
  mid=(lo+hi)*.5;n+=1
  if positive_segment(coeff,mid,eps):lo=mid
  else:hi=mid
 return lo*.99,n
def optimize_guarded(fun,base,free,pre,deform,maxiter=100,gtol=1e-5,memory=12,eps=EPS):
 """Run L-BFGS inverse updates with descent/Armijo and certified determinant-positive steps.
 The optimizer never adopts a failed or uncertified numeric step.
 """
 u=np.zeros(len(free)*3);f,g=fun(u);g=np.asarray(g,float)
 if not np.isfinite(f) or not np.isfinite(g).all():raise ValueError('nonfinite starting objective')
 S=[];Y=[];R=[];iters=0;certs=0;backtracks=0;minStep=1.;minDet=float(np.linalg.det(deform(base)).min())
 if minDet<=eps:raise ValueError('nonpositive starting material')
 msg='iteration limit'
 for k in range(maxiter):
  if np.max(abs(g))<gtol:msg='gradient converged';break
  q=g.copy();aa=[]
  for sv,yv,r in zip(S[::-1],Y[::-1],R[::-1]):
   a=r*float(sv@q);aa.append(a);q-=a*yv
  if S:
   scale=float(S[-1]@Y[-1])/max(1e-30,float(Y[-1]@Y[-1]));scale=float(np.clip(scale,1e-6,1e3))
  else:scale=1.
  q*=scale
  for sv,yv,r,a in zip(S,Y,R,aa[::-1]):
   q+=sv*(a-r*float(yv@q))
  p=-q;gp=float(g@p)
  if not np.isfinite(gp) or gp>=-1e-14*max(1.,float(g@g)):
   S=[];Y=[];R=[];p=-g;gp=-float(g@g)
  X=base.copy();X[free]+=u.reshape(-1,3)/pre[:,None];D=np.zeros_like(base);D[free]=p.reshape(-1,3)/pre[:,None]
  c=determinant_coefficients(deform(X),deform(D));step,n=max_step(c,eps);certs+=n
  if step<1e-12:msg='no certified material step';break
  ok=False
  for j in range(30):
   v=u+step*p;X1=base.copy();X1[free]+=v.reshape(-1,3)/pre[:,None]
   Jmin=float(np.linalg.det(deform(X1)).min())
   if Jmin>eps:
    f1,g1=fun(v)
    if np.isfinite(f1) and np.isfinite(g1).all() and f1<=f+1e-4*step*gp:
     ok=True;break
   step*=.5;backtracks+=1
   if step<1e-12:break
  if not ok:msg='Armijo search stopped without accepting a failed step';break
  sv=v-u;yv=np.asarray(g1,float)-g;sy=float(sv@yv)
  if sy>1e-12*np.linalg.norm(sv)*np.linalg.norm(yv) and sy>1e-30:
   S.append(sv);Y.append(yv);R.append(1./sy)
   if len(S)>memory:S.pop(0);Y.pop(0);R.pop(0)
  u=v;f=float(f1);g=np.asarray(g1,float);iters+=1;minStep=min(minStep,step);minDet=min(minDet,Jmin)
 return SimpleNamespace(x=u,nit=iters,fun=f,jac=g,success=msg=='gradient converged',message=msg,certificateChecks=certs,backtracks=backtracks,minAcceptedStep=minStep,minAcceptedDet=minDet)
