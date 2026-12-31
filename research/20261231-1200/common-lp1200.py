"""Sequential linearized correction around exact harmonic target lift.
All material and ambient strong monotonicity gates checked nonlinearly
after each correction; no failed step accepted as numerical homotopy
state. Poised 90-degree chart feasibility only, not actual movement."""
from pathlib import Path
src=Path('research/20261231-1200/common-fast1200.py').read_text()
src=src.replace("tag=f'commonfast-","tag=f'commonlp-")
# Reuse common numerical target scaffolding; replace only optimizer.
start=src.index("def optimize(prev,t):");end=src.index("\nt=0.;prev=node.copy()",start)
new="""def optimize(prev,t):
 from scipy.optimize import linprog
 from scipy.sparse import hstack
 d,dest=targets(t)
 deltaFree=fac.solve(ak*AJ.T@(transform(g.X[aux],1,t)-AJ@prev))if len(aux)else np.zeros_like(prev)
 seed=project(prev+deltaFree+lift(d-V@(prev+deltaFree)[support]),d)
 targetSlide=transform(g.X[released],1,t)if len(released)else None
 def slideMax(Y):
  if not len(released):return 0.
  return float(np.abs(np.einsum('ij,ijk->ik',sw,Y[sj])-targetSlide).max())
 def ok(m,Y):return good(m)and slideMax(Y)<=.0500001
 q=met(seed,t);best=seed.copy();bestq=q
 if ok(q,seed):return seed,q,0
 # Corrections around the new exact owner target, not accepted as a path
 # until all nonlinear gates pass. L1 minimal correction avoids biasing
 # unconstrained distant nodes unnecessarily.
 trust=.7
 for it in range(1,min(iters,12)+1):
  N3=3*N;ru=[];cu=[];vu=[];rhs=[];re=[];ce=[];ve=[];eq=[]
  def row(cols,vals,b):
   k=len(rhs);cols=np.asarray(cols,int).ravel();v=np.asarray(vals,float).ravel();keep=np.abs(v)>1e-15;ru.extend([k]*int(keep.sum()));cu.extend(cols[keep]);vu.extend(v[keep]);rhs.append(float(b))
  def erow(cols,vals,b):
   k=len(eq);re.extend([k]*len(cols));ce.extend(np.asarray(cols,int));ve.extend(np.asarray(vals,float));eq.append(float(b))
  A=g.J(seed,ia,ib,h);Jm=A[active];im,jm=ia[active],ib[active];u,s,v=np.linalg.svd(Jm,full_matrices=False);det=np.linalg.det(Jm);cof=np.stack([np.cross(Jm[:,:,1],Jm[:,:,2]),np.cross(Jm[:,:,2],Jm[:,:,0]),np.cross(Jm[:,:,0],Jm[:,:,1])],axis=2);gs=np.stack([u[:,:,i,None]*v[:,None,i,:]for i in range(3)],axis=1)
  vals=[s[:,2],s[:,0],det,s[:,1]*s[:,2],s[:,0]*s[:,1]]
  grads=[gs[:,2],gs[:,0],cof,s[:,2,None,None]*gs[:,1]+s[:,1,None,None]*gs[:,2],s[:,0,None,None]*gs[:,1]+s[:,1,None,None]*gs[:,0]]
  masks=[np.ones(len(Jm),bool)]*3+[surf,surf]
  reserve=.001
  for k,(val,grad,mask) in enumerate(zip(vals,grads,masks)):
   limits=[('lo',.5)]if k in [0,3]else [('hi',2.)]if k in [1,4]else [('lo',.5),('hi',2.)]
   for typ,limit in limits:
    sign=-1 if typ=='lo'else 1;slack=sign*(limit-val)
    for a in np.flatnonzero(mask&(slack<max(.10,6*trust/h))):
     gg=grad[a].T/h*sign;aa=(3*im[a,None]+np.arange(3)[:,None]).T if False else 3*im[a,:,None]+np.arange(3);bb=3*jm[a,:,None]+np.arange(3);row(np.r_[aa.ravel(),bb.ravel()],np.r_[-gg.ravel(),gg.ravel()],slack[a]-reserve)
  R0=R(t);S0=.5*(R0.T@A+(R0.T@A).transpose(0,2,1));ev,E=np.linalg.eigh(S0)
  for i,k in zip(*np.where(ev<.035+6*trust/h)):
   e=E[i,:,k];grad=R0@np.outer(e,e);gg=-grad.T/h;aa=3*ia[i,:,None]+np.arange(3);bb=3*ib[i,:,None]+np.arange(3);row(np.r_[aa.ravel(),bb.ravel()],np.r_[-gg.ravel(),gg.ravel()],ev[i,k]-.014)
  for a in V:
   for k in range(3):erow(3*support+k,a,0.)
  if len(released):
   z=np.einsum('ij,ijk->ik',sw,seed[sj])-targetSlide
   for i in range(len(z)):
    for k in range(3):
     cols=3*sj[i]+k;row(cols,sw[i],.049-z[i,k]);row(cols,-sw[i],.049+z[i,k])
  C=coo_matrix((vu,(ru,cu)),shape=(len(rhs),N3)).tocsr();E0=coo_matrix((ve,(re,ce)),shape=(len(eq),N3)).tocsr()
  res=linprog(np.ones(2*N3),A_ub=hstack([C,-C],format='csr'),b_ub=np.asarray(rhs),A_eq=hstack([E0,-E0],format='csr'),b_eq=np.asarray(eq),bounds=(0,trust),method='highs',options={'time_limit':25.})
  if not res.success:
   print(tag,'LP failed target',round(t,5),'it',it,'rows',len(rhs),'status',res.status,flush=True);break
  delta=(res.x[:N3]-res.x[N3:]).reshape(N,3)
  Y=project(seed+delta,d);m=met(Y,t)
  print(tag,'LP target',round(t,5),'it',it,'rows',len(rhs),'bad',m['badTets'],'mono',m['monotoneBadTets'],'slideMax',round(slideMax(Y),4),flush=True)
  if key(m)<key(bestq):best=Y.copy();bestq=m
  if ok(m,Y):return Y,m,it
  seed=Y;trust=max(.15,trust*.65)
 return best,bestq,it
"""
src=src[:start]+new+src[end:]
# Cap the outer loop for a numerical feasibility screen.
src=src.replace("if time.time()-t0>800:","if time.time()-t0>600:")
exec(compile(src,str(Path('research/20261231-1200/common-fast1200.py')),'exec'))
