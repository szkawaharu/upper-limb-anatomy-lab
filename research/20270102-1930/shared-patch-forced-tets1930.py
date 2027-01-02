"""Numerical H1.5 common patch with actual material trace interpolation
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
 C=proj(A);M=T.T@C;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];k=np.clip((.025-ev)/np.maximum(1-ev,1e-12),0,1);return C*(1-k[:,None,None])+T*k[:,None,None]
# Tetra entirely determined by equality: immutable material or monotone violations.
forcedMask=np.zeros(N,bool);forcedMask[fixed]=True;ff=forcedMask[ia].all(1)&forcedMask[ib].all(1)
A0=Yref.copy();V=J(A0,ia[ff],ib[ff],h);M=T.T@V;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0]
q=met(V);q.update(tets=int(ff.sum()),monoMin=float(ev.min()),monoBad=int((ev<.005).sum()))
print('fixed tets',q,flush=True);(out/f'shared-patch-forced-tets1930-{boxidx}-h{h:g}.json').write_text(json.dumps(dict(scope='numerical forced tetra necessary screen',trace=rec,metrics=q,releaseReady=False),indent=2)+'\n')
