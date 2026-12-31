"""Numerically screen a separate provisional contact boundary chart.
Not an attachment decision, published pose, or proof of feasibility."""
from pathlib import Path
import sys
thr=float(sys.argv[2]);weight=float(sys.argv[3]);iters=int(sys.argv[4]);sys.argv=[sys.argv[0],sys.argv[1]]
s=Path('research/20270101-0200/lower-source-contact-hypothesis0200.py').read_text();exec(compile(s[:s.index('out=[]')],'base','exec'))
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def proj('):s.index('g.metrics=')])
hyp=np.flatnonzero(abs(d)<=thr);fixed1=np.unique(j[hyp][ww[hyp]>0]);assert not np.intersect1d(fixed0,fixed1).size;fix=np.union1d(fixed0,fixed1);free=np.setdiff1d(np.arange(N),fix);Y0=node.copy();Y0[fixed1]=transform(node[fixed1]);d0=Y0-node
name=f'lower-hypothesis-contact-a135-h{h:g}-t{thr:g}-w{weight:g}0200';mu=1e-5;aa=ia.ravel();bb=ib.ravel();M=len(ia)
A=2*K+weight*L+diags(np.full(N,mu));fac=splu(A[free][:,free].tocsc());cross=A[free][:,fix]@Y0[fix];rhsFit=rhs+L@node
def solve(rhs):
 Y=Y0.copy();Y[free]=fac.solve(rhs[free]-cross);return Y
# harmonic or soft fidelity seed; exact provisional node ownership.
Y=solve(2*K@node+weight*rhsFit+mu*node)
def assess(Y):
 A=J(Y,ia,ib,h);q=report(Y);B=T.T@A;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];sv=np.linalg.svd(A,compute_uv=False);dt=np.linalg.det(A)
 bad=np.maximum(.5-sv[:,2],0)**2+np.maximum(sv[:,0]-2,0)**2+np.maximum(.5-dt,0)**2+np.maximum(dt-2,0)**2+np.maximum(.5-sv[:,1]*sv[:,2],0)**2+np.maximum(sv[:,0]*sv[:,1]-2,0)**2
 q.update(materialSeverity=float(bad.sum()),monoSeverity=float(np.sum(np.maximum(.012-v,0)**2)));return q
def rank(q):return (q['badTets']+q['monoBad']>0,q['materialSeverity']+q['monoSeverity'],q['fitRMSMm'])
def valid(q):return not(q['badTets']or q['monoBad'])
def mono(A):
 B=T.T@A;S0=(B+B.transpose(0,2,1))*.5;v,U=np.linalg.eigh(S0);return T@(B-S0+(U*np.maximum(v,.035)[:,None,:])@U.transpose(0,2,1))
def scatter(Q):
 R=Q.transpose(0,2,1).reshape(-1,3)*h;return np.stack([np.bincount(bb,weights=R[:,k],minlength=N)-np.bincount(aa,weights=R[:,k],minlength=N)for k in range(3)],1)
q=assess(Y);best=Y.copy();bestq=q;hist=[dict(iteration=0,**q)];U=np.zeros((M,3,3));V=np.zeros_like(U)
for it in range(1,iters+1):
 A=J(Y,ia,ib,h);C1=mono(A+U);C2=proj(A+V);Y=solve(scatter(C1-U)+scatter(C2-V)+weight*rhsFit+mu*node);A=J(Y,ia,ib,h);U+=A-C1;V+=A-C2
 if it%10==0 or it==iters:
  q=assess(Y);hist.append(dict(iteration=it,**q))
  if rank(q)<rank(bestq):bestq=q;best=Y.copy()
  if it%30==0 or valid(q):print(name,it,q['badTets'],q['monoBad'],q['fitRMSMm'],q['materialSeverity'],round(time.time()-ts),flush=True)
  if valid(q):break
 if time.time()-ts>190:break
assert np.array_equal(best[fix],Y0[fix]);out=dict(scope=__doc__,tag=name,step=h,thresholdMm=thr,weight=weight,sourceHypotheticalPoints=len(hyp),unchangedTrueTrunkNodes=len(fixed0),hypotheticalScapulaNodes=len(fixed1),history=hist,best=bestq,seconds=time.time()-ts,releaseReady=False)
if valid(bestq):
 f=D/(name+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=best,referenceRotation=T,pinTrunk=fixed0,hypothesisPins=hyp,hypothesisNodes=fixed1);out.update(fieldSHA=H(best.tobytes()),fileSHA=H(f.read_bytes()))
(G/(name+'.json')).write_text(json.dumps(out,indent=2));print('DONE',name,bestq,flush=True)
