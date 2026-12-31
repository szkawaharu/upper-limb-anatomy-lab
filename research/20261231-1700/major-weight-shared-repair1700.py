"""Local projected material repair of independently derived same-weight
guide field with all middle support/true owner/H2 nodes frozen. The
guide itself is only a soft research comparison, no new attachments.
Repair original numerical material bounds, then exact independent
checks and bone/mixed audits. Unaccepted failures remain explicit."""
from pathlib import Path
import ast
p=Path('research/20261231-1700/major-weight-guide1700.py').read_text()
old="exec(compile(s,'major-weight-guide','exec'))";exec(compile(p.rsplit(old,1)[0],'weight-guide-prepare','exec'))
# Execute initialization only; generate the .01 guide candidate ourselves.
s=s[:s.index("history=[];best=None")]
exec(compile(s,'weight-guide-initialization','exec'))
from scipy.optimize import minimize
weight=.01;A=K+weight*L+diags(np.full(N,mu));Af=A[free][:,free].tocsr();M=diags(1/Af.diagonal());b=K@ref+weight*rhs+mu*ref;b=b[free]-A[free][:,fixed]@base[fixed];U=base.copy()
for k in range(3):x,info=cg(Af,b[:,k],x0=base[free,k],M=M,rtol=1e-8,maxiter=1400);assert info==0;U[free,k]=x
seed=U.copy();tag='major-weight-shared-repair-a105-h4-1700';totalT=len(ia);hist=[]
# Numeric material and strong monotonicity checks at the exact original thresholds.
def violations(Y):
 A=J(Y,ia,ib,h);sv=np.linalg.svd(A,compute_uv=False);de=np.linalg.det(A);B=T.T@A;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];mn=np.minimum.reduce([sv[:,2],de,sv[:,2]*sv[:,1]]);mx=np.maximum.reduce([sv[:,0],de,sv[:,0]*sv[:,1]])
 return (mn<.5)|(mx>2)|(v<.012),mn,mx,v
def receipt(Y,label):
 bad,mn,mx,v=violations(Y);g0=np.linalg.norm(W@Y-guide,axis=1);gc=np.linalg.norm(Wc@Y-q,axis=1);r=dict(label=label,badTets=int(bad.sum()),minMaterial=float(mn.min()),maxMaterial=float(mx.max()),monoMin=float(v.min()),guideRMSMm=float(np.sqrt(np.mean(g0*g0))),virtualGuideRMSMm=float(np.sqrt(np.mean(gc*gc))));hist.append(r);print(r,flush=True);return bad,r
bad,r0=receipt(U,'unconstrained guide');assert np.array_equal(U[fixed],base[fixed]);I=np.eye(3)
# Select offender and two incident one-rings. Keep all other good nodes fixed.
for outer in range(5):
 bad,r0=receipt(U,'outer'+str(outer))
 if not bad.any():break
 nodes=np.setdiff1d(np.unique(np.r_[ia[bad].ravel(),ib[bad].ravel()]),fixed)
 for _ in range(2):
  hit=(np.isin(ia,nodes)|np.isin(ib,nodes)).any(1);nodes=np.setdiff1d(np.unique(np.r_[nodes,ia[hit].ravel(),ib[hit].ravel()]),fixed)
 if not len(nodes):break
 hit=(np.isin(ia,nodes)|np.isin(ib,nodes)).any(1);ai,bi=ia[hit],ib[hit];aa=ai.ravel();bb=bi.ravel();K0=K[nodes][:,nodes];nbase=U.copy();count=0
 # small interior reserve only when a strict bound is feasible; no relaxation.
 L0=.50001;U0=1.99999;mon=.01201
 def unpack(x):
  Y=nbase.copy();Y[nodes]=x.reshape(-1,3);return Y
 def pd(M):
  p0=M[:,0,0];p1=p0*M[:,1,1]-M[:,0,1]**2;p2=M[:,0,0]*(M[:,1,1]*M[:,2,2]-M[:,1,2]**2)-M[:,0,1]*(M[:,0,1]*M[:,2,2]-M[:,1,2]*M[:,0,2])+M[:,0,2]*(M[:,0,1]*M[:,1,2]-M[:,0,2]*M[:,1,1]);return (p0>1e-12)&(p1>1e-12)&(p2>1e-12)
 def hinge(x):
  z=np.minimum(x-L0,0)+np.maximum(x-U0,0);return z*z,2*z
 def obj(x):
  Y=unpack(x);A=J(Y,ai,bi,h);gr=A.transpose(0,2,1)@A;det=np.linalg.det(A);cs=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);cg=cs.transpose(0,2,1)@cs;ok=pd(gr-L0*L0*I)&pd(U0*U0*I-gr)&(det>L0)&(det<U0)&pd(cg-L0*L0*I)&pd(U0*U0*I-cg)
  use=~ok;loss=0.;DG=np.zeros_like(A)
  if use.any():
   Z=A[use];u,s,v=np.linalg.svd(Z,full_matrices=False);dt=det[use];l,ds=hinge(s);loss+=l.sum();amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];l1,dl=hinge(amin);l2,dh=hinge(amax);loss+=(l1+l2).sum();ds[:,0]+=dh*s[:,1];ds[:,1]+=dh*s[:,0]+dl*s[:,2];ds[:,2]+=dl*s[:,1];ld,dd=hinge(dt);loss+=ld.sum();DG[use]=(u*ds[:,None,:])@v+dd[:,None,None]*cs[use]
  B=T.T@A;Z=(B+B.transpose(0,2,1))*.5;use=~pd(Z-mon*I)
  if use.any():
   e,v=np.linalg.eigh(Z[use]);err=np.minimum(e-mon,0);loss+=np.sum(err*err);DG[use]+=T@((v*(2*err)[:,None,:])@v.transpose(0,2,1))
  edge=DG.transpose(0,2,1).reshape(-1,3)/h;G0=np.stack([np.bincount(bb,weights=edge[:,k],minlength=N)-np.bincount(aa,weights=edge[:,k],minlength=N)for k in range(3)],1);d=Y[nodes]-seed[nodes];reg=1e-7;loss+=reg*np.sum(d*d)/(h*h);G0[nodes]+=2*reg*d/(h*h)
  return float(loss),G0[nodes].ravel()
 def cb(x):
  global count
  count+=1
  if count%30==0:
   v0=obj(x)[0];print('repair',outer,count,'activeTets',len(ai),'free',len(nodes),'loss',v0,'sec',round(time.time()-ts),flush=True)
  if time.time()-ts>410:raise TimeoutError
 try:
  sol=minimize(obj,U[nodes].ravel(),jac=True,method='L-BFGS-B',callback=cb,options=dict(maxiter=300,ftol=1e-15,gtol=1e-8,maxcor=12,maxls=25));U=unpack(sol.x)
 except TimeoutError:break
 if time.time()-ts>410:break
bad,final=receipt(U,'final');assert np.array_equal(U[fixed],base[fixed]);rec=dict(scope=__doc__,tag=tag,seedTag='major-shared-a105-h4-1700',initial=r0,final=final,history=hist,frozenActualSupport=len(fixed),seconds=time.time()-ts,releaseReady=False)
if not bad.any():
 path=D/(tag+'.npz');np.savez_compressed(path,lo=lo,n=n,step=h,field=U,referenceRotation=T,pinTrunk=fixed,pinScapula=np.empty(0,int),oldChartNodes=z['oldChartNodes']);rec.update(fieldSHA=H(U.tobytes()),fileSHA=H(path.read_bytes()))
(G/(tag+'.json')).write_text(json.dumps(rec,indent=2))
