"""Independent common middle/posterior chart with exact previous checked
posterior source-cell support retained. New reference rotation is only
a mathematical certificate basis, not bone rotation. Original middle
scapula and humerus owners also retained; no attachment change."""
from pathlib import Path
import numpy as np,json,sys,hashlib,time
s=Path('research/20261231-2030/shared-midpost-chart2030.py').read_text()
exec(compile(s[:s.index('for wt in [0.,.01')].replace('(ev<.012)','(ev<.007)'),'build-common-source','exec'))
# Preserve exact source evaluation for posterior: all nonzero source
# canonical child coordinates plus all virtual source points.
G=Path('../grid2100');seed6='deltpost-a135-h6-mix0.25-1900-stockguard1900-screen1930-backtrack90-adaptive1930-quad2000-none-latest-t1-w0.05-m0.003-snapshot1000-atten3-2000-contact-priority2000-nested1930';a=np.load(D/(seed6+'.npz'));P0=D/(seed6+'-part');xp=np.fromfile(P0/'deltpost-source-mm.bin','<f8').reshape(-1,3);xp=np.r_[xp,parts[1]['virtual']];jp,wp=weights(xp,lo,n,h);used=np.unique(jp[wp>1e-12]);ii=np.rint((node[used]-a['lo'])/a['step']).astype(int);assert ((ii>=0)&(ii<a['n'])).all();ix=np.ravel_multi_index(ii.T,tuple(a['n']));assert not np.intersect1d(used,fixedGroups[0]).size
ol=np.intersect1d(used,fixedGroups[1]);assert np.max(np.abs(a['field'][ix[np.searchsorted(used,ol)]]-ownerRef[ol]))<1e-9
ownerRef[used]=a['field'][ix];fixed=np.union1d(fixed,used);free=np.setdiff1d(np.arange(N),fixed)
T=np.asarray(json.load(open(G/'preserve-h6-scan2100.json'))['rows'][1]['referenceRotation']);fixedMask=np.zeros(N,bool);fixedMask[fixed]=True;full=fixedMask[ia].all(1)&fixedMask[ib].all(1)
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();s=s[s.index('def proj('):s.index('g.metrics=met')].replace('.515','.501').replace('1.985','1.998');exec(s)
def projM(A0):
 C=proj(A0);M=T.T@C;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];k=np.clip((.012-ev)/np.maximum(1-ev,1e-12),0,1);C=C*(1-k[:,None,None])+T*k[:,None,None];C[full]=J(ownerRef,ia[full],ib[full],h);return C
# Original source rigid reference on free nodes, never use failed joint
# fields as an adopted seed. The frozen posterior itself passed prior gates.
# Use the previously passing prior H6 chart throughout its overlapping
# box, not a rejected common candidate. Extend only its two new z layers
# from the two adjacent source chart layers. Smooth Dirichlet correction
# follows exact original scapula owner values and frozen posterior.
oldShape=tuple(a['n']);vi=np.rint((node-a['lo'])/h).astype(int)
assert ((vi[:,:2]>=0)&(vi[:,:2]<a['n'][:2])).all() and (vi[:,2]<a['n'][2]).all()
v0=vi.copy();v0[:,2]=np.maximum(v0[:,2],0);v1=v0.copy();v1[:,2]=np.where(vi[:,2]<0,1,v0[:,2]);i0=np.ravel_multi_index(v0.T,oldShape);i1=np.ravel_multi_index(v1.T,oldShape)
srcRef=a['field'][i0].copy()+np.minimum(vi[:,2],0)[:,None]*(a['field'][i1]-a['field'][i0]);assert np.array_equal(srcRef[used],ownerRef[used])
delta=np.zeros_like(srcRef);delta[fixed]=ownerRef[fixed]-srcRef[fixed]
print('original checked extension max middle pin correction',float(np.linalg.norm(delta[fixedGroups[0]],axis=1).max()),'rms',float(np.sqrt(np.mean(np.sum(delta[fixedGroups[0]]**2,axis=1)))),'extrapolation nodes',int((vi[:,2]<0).sum()),flush=True)
# harmonic / biharmonic corrections, localized screened versions.
L0=K0+diags(np.full(N,1e-7));its=[]
for T0 in [a['referenceRotation'], np.asarray(json.load(open(G/'preserve-h6-scan2100.json'))['rows'][1]['referenceRotation'])]:
 T=T0
 for order,screen in [(1,0),(1,.05),(2,0),(2,.05)]:
  Q=(L0 if order==1 else L0.T@L0)+diags(np.full(N,screen))
  delta[free]=splu(Q[free][:,free].tocsc()).solve(-(Q[free][:,fixed]@delta[fixed]));u=srcRef+delta;u[fixed]=ownerRef[fixed];q0=assess(u);its.append((q0,u.copy(),T.copy(),order,screen));print('prior extension',order,screen,q0,flush=True)
its.sort(key=lambda v:(v[0]['badTets']+v[0]['monoBad'],v[0]['stockRMSMm']));bestQ,Y,T,order,screen=its[0];ref=Y.copy();best=Y.copy();bestScore=score(Y);valid=good(bestQ);hist=[];tag='shared-preserve-prior-extend2100-h6';print('fixed',len(fixed),'posterior source support',len(used),'full fixed tets',int(full.sum()),'initial',bestQ,flush=True)
# Close to original middle guide, posterior source support is invariant.
for wt in [0.,.0001,.0005,.002]:
 LL=K0+wt*L+diags(np.full(N,mu));fac=splu(LL[free][:,free].tocsc());fixedTerm=LL[free][:,fixed]@ownerRef[fixed];B0=wt*rhs0+mu*ref;Y=best.copy();dual=np.zeros((len(ia),3,3))
 for it in range(1,501):
  A0=J(Y,ia,ib,h);C=projM(A0+dual);tar=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+B0;Y[free]=fac.solve(rhs[free]-fixedTerm);Y[fixed]=ownerRef[fixed];dual+=J(Y,ia,ib,h)-C
  if it%25==0 or it==1:
   q=assess(Y);sc=score(Y);key=(q['badTets']+q['monoBad'],sc);key0=(bestQ['badTets']+bestQ['monoBad'],bestScore)
   if key<key0:best=Y.copy();bestQ=q;bestScore=sc;valid=good(q)
   hist.append(dict(wt=wt,it=it,best=bestQ,raw=q))
   if it%100==0:
    print('preserve',wt,it,'raw',key[0],'best',bestQ['badTets'],bestQ['monoBad'],'rms',bestQ['stockRMSMm'],'seconds',round(time.time()-ts),flush=True)
    f=D/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=best,referenceRotation=T,pinScapula=fixedGroups[0],pinHumerus=fixedGroups[1],posteriorFrozenNodes=used);(G/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,tag=tag,posteriorFrozen=len(used),fixedTets=int(full.sum()),best=bestQ,history=hist,fieldSHA=H(best.tobytes()),fileSHA=H(f.read_bytes()),releaseReady=False),indent=2))
  if time.time()-ts>540:break
 if time.time()-ts>540:break
print('DONE',valid,bestQ,flush=True)
