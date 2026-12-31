"""Fit capped source-ray coverage clues as a soft ambient displacement
from checked material alpha5. Compare exact posterior preservation vs
broader local common mid/post free supports (true owner anchors fixed).
Far nodes held exactly; no bone/coverage/contact threshold relaxed.
Candidate not accepted until independent exact checks and actual view."""
from pathlib import Path
import numpy as np,json,sys,itertools,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
D=Path('../grid1400');G=Path('../grid2200');tag='mid-contact-alpha-polish2130-5';a=np.load(D/(tag+'.npz'));Y=a['field'];n=a['n'];h=float(a['step']);T=a['referenceRotation'];N=len(Y);node=np.indices(tuple(n)).reshape(3,-1).T*h+a['lo'];owners=np.union1d(a['pinScapula'],a['pinHumerus']);post=a['posteriorFrozenNodes']
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
ia,ib=tetra_edges(n);K=graph(ia,ib,N);mode=sys.argv[1];assert mode in ['mid','common'];r=[q for q in json.load(open(G/'ray-safe-guide10mm2200.json'))['rows']if q['safeAlpha']>.1 and (mode=='common'or q['muscle']=='v60DeltMid')]
X=np.array([q['source']for q in r]);target=np.asarray([q['safeDelta']for q in r]);j,w=weights(X,a['lo'],n,h);W=coo_matrix((w.ravel(),(np.repeat(np.arange(len(X)),4),j.ravel())),shape=(len(X),N)).tocsr()
support=np.unique(j[w>1e-12]);coord=np.indices(tuple(n)).reshape(3,-1).T
# Local support radius in lattice units, preserve every other node.
near=np.zeros(N,bool)
for i in support:near|=np.max(np.abs(coord-coord[i]),axis=1)<=5
fixed=np.union1d(np.flatnonzero(~near),owners)
if mode=='mid':fixed=np.union1d(fixed,post)
free=np.setdiff1d(np.arange(N),fixed);release=np.setdiff1d(post,fixed);print('mode',mode,'point count',len(X),'free nodes',len(free),'posterior support locally free',len(release),flush=True)
# Soft target term, screened smoothing. Relative shape unchanged at fixed
# nodes, no direct assignment to bone or ray.
mass=np.full(len(X),1000./len(X));L=W.T@diags(mass)@W;rhs=W.T@(mass[:,None]*target)
rows=[];best=None;diag=None;ts=time.time()
for lam in [.015,.05,.15,.5]:
 M=K+lam*L+diags(np.full(N,.025));d=np.zeros_like(Y);d[free]=splu(M[free][:,free].tocsc()).solve(lam*rhs[free]);assert np.array_equal(d[fixed],np.zeros_like(d[fixed]))
 targetProgress=np.einsum('ij,ij->i',W@d,target).sum()/max(np.sum(target*target),1e-12);J0=J(Y,ia,ib,h);Jd=J(d,ia,ib,h)
 for t in [1.,.75,.5,.25,.1,.05,.02]:
  A=J0+t*Jd;q=met(A);M0=T.T@A;ev=np.linalg.eigvalsh((M0+M0.transpose(0,2,1))*.5)[:,0];score=float(t*targetProgress);q.update(lam=lam,scale=t,guideProgress=score,monoMin=float(ev.min()),monoBad=int((ev<.005).sum()),maxDelta=float(np.linalg.norm(t*d,axis=1).max()));rows.append(q);print(lam,t,q['badTets'],q['monoBad'],round(score,4),flush=True)
  if score>=.04 and (diag is None or (q['badTets']+q['monoBad'],-score)<(diag[2]['badTets']+diag[2]['monoBad'],-diag[0])):diag=(score,Y+t*d,q)
  if not(q['badTets']or q['monoBad'])and score>0 and(best is None or score>best[0]):best=(score,Y+t*d,q)
tag2='ray-guide-fit-large2200-'+mode;out=dict(scope=__doc__,mode=mode,pointCount=len(r),freeNodes=len(free),posteriorSupportFree=len(release),rows=rows,best=best[2]if best else None,seconds=time.time()-ts,releaseReady=False)
if best:
 U=best[1];assert np.array_equal(U[fixed],Y[fixed]);kw={k:a[k]for k in a.files};kw['field']=U;kw['locallyReleasedPosteriorNodes']=np.union1d(a['locallyReleasedPosteriorNodes'],release);np.savez_compressed(D/(tag2+'.npz'),**kw)
if diag:
 U=diag[1];assert np.array_equal(U[fixed],Y[fixed]);kw={k:a[k]for k in a.files};kw['field']=U;kw['locallyReleasedPosteriorNodes']=np.union1d(a['locallyReleasedPosteriorNodes'],release);np.savez_compressed(D/(tag2+'-unaccepted.npz'),**kw);out['diagnosticUnaccepted']=diag[2]
(G/(tag2+'.json')).write_text(json.dumps(out,indent=2));print('best',best[2]if best else None)
