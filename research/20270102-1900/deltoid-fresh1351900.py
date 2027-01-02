"""Fresh common middle/posterior chart material-only initializer at measured
135; original rigid source 65 owner nodes; no previously rejected field as
seed. Not a geometry acceptance or an actual device test."""
from pathlib import Path
import numpy as np,itertools,sys,json,hashlib,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
sys.argv=[sys.argv[0],'6','0,0,0']
s=Path('research/20261231-2030/shared-midpost-chart2030.py').read_text();exec(compile(s[:s.index('for wt in [0.,.01')].split("# Preserve posterior checked shape")[0],'fresh-original-source-frames','exec'))
G=Path('../grid1900');coord=np.indices(tuple(n)).reshape(3,-1).T;aa2=[];cc2=[];vv2=[];m0=0
for axis in range(3):
 ii=np.flatnonzero((coord[:,axis]>0)&(coord[:,axis]<n[axis]-1));st=int(np.prod(n[axis+1:]));aa2.extend(np.repeat(np.arange(m0,m0+len(ii)),3));cc2.extend(np.c_[ii-st,ii,ii+st].ravel());vv2.extend(np.tile([1.,-2.,1.],len(ii)));m0+=len(ii)
SM=coo_matrix((vv2,(aa2,cc2)),shape=(m0,N)).tocsr();mu=1e-5;LL=K0+.025*SM.T@SM+diags(np.full(N,mu));fac=splu(LL[free][:,free].tocsc());fixedTerm=LL[free][:,fixed]@ownerRef[fixed];Y=ref.copy();dual=np.zeros((len(ia),3,3));best=Y.copy();bestQ=assess(Y);valid=good(bestQ);obj=lambda y:.025*np.sum((SM@y)**2);cost=obj(best);history=[]
for it in range(1,76):
 A0=J(Y,ia,ib,h);C=projM(A0+dual);tar=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+mu*ref;Y[free]=fac.solve(rhs[free]-fixedTerm);Y[fixed]=ownerRef[fixed];dual+=J(Y,ia,ib,h)-C
 if it%25==0 or it==1:
  q=assess(Y);sc=obj(Y)
  if (good(q)and (not valid or sc<cost))or(not valid and q['badTets']+q['monoBad']<bestQ['badTets']+bestQ['monoBad']):best=Y.copy();bestQ=q;cost=sc;valid=good(q)
  elif valid and q['badTets']<len(ia)*.04:
   for alpha in [.1,.25,.5,.75]:
    u=best+alpha*(Y-best);u[fixed]=ownerRef[fixed];r=assess(u)
    if good(r)and obj(u)<cost:best=u.copy();bestQ=r;cost=obj(u)
  history.append(dict(iteration=it,raw=q,best=bestQ));print('fresh',it,q['badTets'],q['monoBad'],bestQ['badTets'],bestQ['monoBad'],flush=True)
assert valid and np.array_equal(best[fixed],ownerRef[fixed])
tag='deltoid-fresh1351900';p=G/(tag+'.npz');np.savez_compressed(p,lo=lo,n=n,step=h,field=best,referenceRotation=T,pinScapula=fixedGroups[0],pinHumerus=fixedGroups[1],posteriorFrozenNodes=np.empty(0,int),locallyReleasedPosteriorNodes=np.empty(0,int));(G/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,history=history,best=bestQ,trueOwnerNodes=len(fixed),fieldSHA=H(best.tobytes()),fileSHA=H(p.read_bytes()),releaseReady=False),indent=2));print(bestQ,flush=True)
