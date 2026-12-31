"""Independent common middle/posterior chart with exact previous checked
posterior source-cell support retained. New reference rotation is only
a mathematical certificate basis, not bone rotation. Original middle
scapula and humerus owners also retained; no attachment change."""
from pathlib import Path
import numpy as np,json,sys,hashlib,time
s=Path('research/20261231-2030/shared-midpost-chart2030.py').read_text()
exec(compile(s[:s.index('for wt in [0.,.01')].replace('(ev<.012)','(ev<.0051)'),'build-common-source','exec'))
# Preserve exact source evaluation for posterior: all nonzero source
# canonical child coordinates plus all virtual source points.
a=np.load(D/(seed+'.npz'));P0=D/'shared-midpost-a135-h12-p000-m0.5-2030-stage001-parts';xp=np.fromfile(P0/'v60DeltPost-source-mm.bin','<f8').reshape(-1,3);xp=np.r_[xp,parts[1]['virtual']];jp,wp=weights(xp,lo,n,h);used=np.unique(jp[wp>1e-12]);ii=np.rint((node[used]-a['lo'])/a['step']).astype(int);assert ((ii>=0)&(ii<a['n'])).all();ix=np.ravel_multi_index(ii.T,tuple(a['n']));assert not np.intersect1d(used,fixedGroups[0]).size
ol=np.intersect1d(used,fixedGroups[1]);assert np.max(np.abs(a['field'][ix[np.searchsorted(used,ol)]]-ownerRef[ol]))<2e-12
ownerRef[used]=a['field'][ix];fixed=np.union1d(fixed,used);free=np.setdiff1d(np.arange(N),fixed)
T=np.asarray(json.load(open(G/'shared-preserve-post2030.json'))['rows'][2]['referenceRotation']);fixedMask=np.zeros(N,bool);fixedMask[fixed]=True;full=fixedMask[ia].all(1)&fixedMask[ib].all(1)
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();s=s[s.index('def proj('):s.index('g.metrics=met')].replace('.515','.50005').replace('1.985','1.99995');exec(s)
def projM(A0):
 C=proj(A0);M=T.T@C;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];k=np.clip((.0059-ev)/np.maximum(1-ev,1e-12),0,1);C=C*(1-k[:,None,None])+T*k[:,None,None];C[full]=J(ownerRef,ia[full],ib[full],h);return C
# Original source rigid reference on free nodes, never use failed joint
# fields as an adopted seed. The frozen posterior itself passed prior gates.
ref=ref.copy();ref[fixed]=ownerRef[fixed];Y=ref.copy();best=Y.copy();bestQ=assess(Y);bestScore=score(Y);valid=good(bestQ);hist=[];tag='shared-preserve-post2030-h12';print('fixed',len(fixed),'posterior source support',len(used),'full fixed tets',int(full.sum()),'initial',bestQ,flush=True)
# Close to original middle guide, posterior source support is invariant.
for wt in [0.,.002,.008,.02]:
 LL=K0+wt*L+diags(np.full(N,mu));fac=splu(LL[free][:,free].tocsc());fixedTerm=LL[free][:,fixed]@ownerRef[fixed];B0=wt*rhs0+mu*ref;Y=best.copy();dual=np.zeros((len(ia),3,3))
 for it in range(1,1001):
  A0=J(Y,ia,ib,h);C=projM(A0+dual);tar=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+B0;Y[free]=fac.solve(rhs[free]-fixedTerm);Y[fixed]=ownerRef[fixed];dual+=J(Y,ia,ib,h)-C
  if it%25==0 or it==1:
   q=assess(Y);sc=score(Y);key=(q['badTets']+q['monoBad'],sc);key0=(bestQ['badTets']+bestQ['monoBad'],bestScore)
   if key<key0:best=Y.copy();bestQ=q;bestScore=sc;valid=good(q)
   hist.append(dict(wt=wt,it=it,best=bestQ,raw=q))
   if it%100==0:
    print('preserve',wt,it,'raw',key[0],'best',bestQ['badTets'],bestQ['monoBad'],'rms',bestQ['stockRMSMm'],'seconds',round(time.time()-ts),flush=True)
    f=D/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=best,referenceRotation=T,pinScapula=fixedGroups[0],pinHumerus=fixedGroups[1],posteriorFrozenNodes=used);(G/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,tag=tag,posteriorFrozen=len(used),fixedTets=int(full.sum()),best=bestQ,history=hist,fieldSHA=H(best.tobytes()),fileSHA=H(f.read_bytes()),releaseReady=False),indent=2))
  if time.time()-ts>280:break
 if time.time()-ts>280:break
print('DONE',valid,bestQ,flush=True)
