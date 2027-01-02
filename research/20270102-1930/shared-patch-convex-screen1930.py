"""Numerical convex necessary-condition only H1.5 common patch with actual material trace interpolation
equalities and original static raw points (not whole boundary or artificial
support pins). No exact chart or output mesh accepted until separately proven.
"""
from pathlib import Path
import sys,json, numpy as np,time
from scipy.linalg import cho_factor,cho_solve
src=Path('research/20270102-1930/shared-patch-traces1930.py').read_text();exec(src[:src.index('print(rec,flush=True)')])
assert not rec['forced2LipBadPairs'] and maxres<1e-8
ts=time.time();refRot=max(bd['properRotationNumericalScreen'],key=lambda q:q['min'])
T=Rotation.from_rotvec(refRot['rotvec']).as_matrix()
# Numerical basis for exact-point constrained system; solve reduced equalities
# after eliminating coordinates forced by full rank support.
fixed=forced;fixedY=YY.copy();free=np.setdiff1d(np.arange(N),fixed)
Rsupport=np.setdiff1d(support,fixed)
A2=E[:,Rsupport].toarray();tar=Y-E[:,fixed]@fixedY
U2,s2,V2=svd(A2,full_matrices=False);r2=int((s2>1e-10).sum());B0=V2[:r2];b0=(U2[:,:r2].T@tar)/s2[:r2,None]
assert len(fixed)+r2==rank,(len(fixed),r2,rank)
bi=np.searchsorted(free,Rsupport);B=np.zeros((r2,len(free)));B[:,bi]=B0
# Initial prior is only the average of independently fresh source-derived
# maps. Enforce trace equality and project material in ADMM.
Yd=evalz(d,node);Ys=evalz(c,node);Yref=(Yd+Ys)/2;Yref[fixed]=fixedY
Yref[free]+=B.T@(b0-B@Yref[free]);assert np.max(abs(E@Yref-Y))<1e-8
ia,ib=tetra_edges(n);aa=ia.ravel();bb=ib.ravel();K0=graph(ia,ib,N)
mu=1e-5;L=K0+diags(np.full(N,mu));fac=splu(L[free][:,free].tocsc());fixTerm=L[free][:,fixed]@fixedY
Z=fac.solve(B.T);schur=B@Z;ch=cho_factor((schur+schur.T)*.5)
def solve(rhs):
 u=fac.solve(rhs[free]-fixTerm);return u-Z@cho_solve(ch,B@u-b0)
def assess(A):
 v=J(A,ia,ib,h);q=met(v);M=T.T@v;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];q.update(monoMin=float(ev.min()),monoBad=int((ev<.005).sum()),traceResidual=float(abs(E@A-Y).max()));return q
def projM(A):
 # convex necessary relaxation: ||J||_2 <= 2 and sym(T^T J)>=.005 I
 # Dykstra projection with 4 inner alternating corrections.
 x=A.copy();p=np.zeros_like(A);q=np.zeros_like(A)
 for _ in range(4):
  u,sv,v=np.linalg.svd(x+p,full_matrices=False);y=(u*np.minimum(sv,1.999)[:,None,:])@v;p=x+p-y
  M=T.T@(y+q);S=(M+M.transpose(0,2,1))*.5;ev,V=np.linalg.eigh(S);add=(V*np.maximum(.006-ev,0)[:,None,:])@V.transpose(0,2,1);x=y+q+T@add;q=y+q-x
 return x
rigid=(node-X.mean(0))@T.T+Y.mean(0);A=rigid.copy();A[free]=solve(K0@rigid+mu*rigid);A[fixed]=fixedY;Yref=A.copy();dual=np.zeros((len(ia),3,3));best=assess(A);history=[];print('INITIAL',N,len(ia),len(fixed),r2,best,flush=True)
for it in range(1,251):
 M=J(A,ia,ib,h);C=projM(M+dual);tg=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tg[:,i],minlength=N)-np.bincount(aa,weights=tg[:,i],minlength=N)for i in range(3)],1)+mu*Yref
 A[free]=solve(rhs);A[fixed]=fixedY;dual+=J(A,ia,ib,h)-C
 if it%25==0 or it==1:
  q=assess(A);history.append(dict(iteration=it,metrics=q));print('IT',it,q['badTets'],q['monoBad'],q['monoMin'],q['traceResidual'],round(time.time()-ts,1),flush=True)
  if q['badTets']+q['monoBad']<best['badTets']+best['monoBad']:best=q
  valid=not(q['singularAbove']or q['monoBad'])and q['traceResidual']<1e-8
  report=dict(scope=__doc__,trace=rec,nodes=N,tets=len(ia),fixed=len(fixed),reducedTraceRank=r2,rotation=refRot,history=history,best=best,seconds=time.time()-ts,convexNecessaryPass=valid,materialPass=not(q['badTets'] or q['monoBad']) and q['traceResidual']<1e-8,releaseReady=False)
  (out/f'shared-patch-convex-screen1930-{boxidx}-h{h:g}.json').write_text(json.dumps(report,indent=2)+'\n')
  if valid:
   break
  if time.time()-ts>360:break
