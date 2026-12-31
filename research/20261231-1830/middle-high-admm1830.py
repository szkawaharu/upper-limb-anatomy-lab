"""High separate middle trapezius material continuation. Strong original
owner nodes fixed exactly, soft stock guide and source-ray target only.
Projected all-plane material interior; only accept exact unchanged
gate numerical candidates, never an ADMM residual as release. Research."""
from pathlib import Path
import sys
s=Path('research/20261231-1830/middle-high-warm1830.py').read_text()
# Execute prep only, without running the prior cold/warm least-squares sweep.
s=s[:s.index("exec(compile(s,'middle-high-warm1830','exec'))")]
exec(compile(s,'warm-prep-builder','exec'))
exec(compile(s[:s.index('hist=[];selected={}')],'warm-prep','exec'))
z=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(z[z.index('def proj('):z.index('g.metrics=met')])
aa=ia.ravel();bb=ib.ravel()
def project(A):
 C=proj(A);z=T.T@C;mine=np.linalg.eigvalsh((z+z.transpose(0,2,1))*.5)[:,0]
 # Convex blend toward T if needed; conservative screen still independently checks actual result.
 q=np.clip((.03-mine)/np.maximum(1-mine,1e-12),0,1)
 return C*(1-q[:,None,None])+T*q[:,None,None]
rows=[];bestGlobal={}
for rwgt in [0.25,1.,3.]:
 base=np.load(D/(tag+f'-ray{rwgt:g}.npz'))['field'];assert good(assess(base))
 best=base.copy();score=lambda q:q['guideRMSMm']**2+rwgt*q['rayRMSMm']**2
 bestQ=assess(best);history=[]
 for wt in [.005,.02,.08,.25,.8,2.5]:
  Lsys=K+wt*(L+rwgt*R0)+diags(np.full(N,mu));B0=wt*(rhs+rwgt*r0)+mu*ref;fac2=splu(Lsys[free][:,free].tocsc());fixedTerm=Lsys[free][:,fixed]@ref[fixed]
  Y=best.copy();dual=np.zeros((len(ia),3,3))
  for it in range(1,181):
   A=J(Y,ia,ib,h);Z=project(A+dual)
   target=(Z-dual).transpose(0,2,1).reshape(-1,3)*h
   r=np.stack([np.bincount(bb,weights=target[:,i],minlength=N)-np.bincount(aa,weights=target[:,i],minlength=N)for i in range(3)],1)+B0
   Y[free]=fac2.solve(r[free]-fixedTerm);Y[fixed]=ref[fixed];a=J(Y,ia,ib,h);dual+=a-Z
   if it%10==0 or it==1:
    q=assess(Y);res=float(np.sqrt(np.mean((a-Z)**2)));history.append(dict(weight=wt,it=it,residual=res,**q))
    if good(q)and score(q)<score(bestQ):best=Y.copy();bestQ=q
    # If almost feasible, interpolate from last strictly feasible point but independently validate each.
    elif q['badTets']<len(ia)*.08:
     for f0 in [.1,.25,.5,.75]:
      trial=best+f0*(Y-best);trial[fixed]=ref[fixed];p=assess(trial)
      if good(p)and score(p)<score(bestQ):best=trial;bestQ=p
   if it%60==0:print('ray',rwgt,'weight',wt,'it',it,'bad',q['badTets'],q['monoBad'],'best',bestQ['guideRMSMm'],bestQ['rayRMSMm'],flush=True)
  rows.append(dict(rayWeight=rwgt,weight=wt,best=bestQ,final=q))
  f0=D/(tag+f'-admm-ray{rwgt:g}.npz');np.savez_compressed(f0,lo=lo,n=n,step=h,field=best,referenceRotation=T,pinScapula=fixed)
 bestGlobal[str(rwgt)]=dict(fieldSHA=H(best.tobytes()),metrics=bestQ,history=history)
(D/(tag+'-admm1830.json')).write_text(json.dumps(dict(scope=__doc__,rows=rows,best=bestGlobal,releaseReady=False),separators=(',',':')))
