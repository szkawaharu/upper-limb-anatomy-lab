"""Local aligned H3 identity reference, actual exact hybrid source partition.
Preserve inherited static raw proxies and all coarse/fine boundary nodes;
no displacement or failed candidate seed. Quantify available support of
the exact refined child faces at the implicated source region."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,itertools
G=Path('../grid1830');P=G/'serratus';O=G/'serratus-localh3-source1830';q=json.load(open(O/'receipt.json'));a=np.load(O/'source.npz');H=lambda b:hashlib.sha256(b).hexdigest();X=a['sourceMm'];F=a['faces'];pa=a['parents'];level=a['levels'];assert q['allEdgeIncidence2']and q['allAreaConservedExact']and H(X.tobytes())==q['sourceMmSHA']and H(F.tobytes())==q['facesSHA']and H(pa.tobytes())==q['parentsSHA']
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
lo=np.array([72.,264.,24.]);n=np.array([13,13,13]);h=3.;hi=lo+(n-1)*h;coord=np.indices(tuple(n)).reshape(3,-1).T;node=coord*h+lo;bd=np.flatnonzero(((coord==0)|(coord==n-1)).any(1));proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);assert proxy.sum()==56829
raw=X[:len(proxy)];inside=((raw>=lo)&(raw<=hi)).all(1);jp,wp=weights(raw[inside&proxy],lo,n,h);fixed=np.union1d(bd,np.unique(jp.ravel()));assert np.isin(jp,fixed).all()
# Independently check identity positions of all local support vertices.
Y=node.copy();jp,wp=weights(raw[inside&proxy],lo,n,h);encoded=np.einsum('ij,ijk->ik',wp,Y[jp]);err=np.max(np.abs(encoded-raw[inside&proxy]),initial=0);assert err<1e-10
ia,ib=tetra_edges(n);J0=J(node,ia,ib,h);assert np.array_equal(J0,np.broadcast_to(np.eye(3),J0.shape))
# Count free node influence on every refined child vertex, with exterior
# children and boundary explicitly fixed. No change to any source pin.
led=json.load(gzip.open(G/'encoded-census/fresh-exact-base1830-ledger.json.gz'));p=np.array(next(r['sourceParentPairs']for r in led if r['A']=='v60DeltPost'and r['B']=='v58Serratus'),int);ps=p[:,1];unique=np.unique(ps);order=np.argsort(pa,kind='stable');pa0=pa[order];groups=[order[np.searchsorted(pa0,k,'left'):np.searchsorted(pa0,k,'right')]for k in unique];ix=np.unique(F[np.concatenate(groups)]);v=X[ix];in0=((v>=lo)&(v<=hi)).all(1);f=np.zeros(len(ix));j,w=weights(v[in0],lo,n,h);f[in0]=(w*(~np.isin(j,fixed))).sum(1);by={}
for k,g in zip(unique,groups):
 u=f[np.searchsorted(ix,np.unique(F[g]))];by[int(k)]=(float(u.min()),float(u.max()),float(u.mean()))
w=np.array([by[int(k)]for k in ps]);out=dict(scope=__doc__,tag='serratus-localh3-identity1830',patchLoMm=lo.tolist(),patchHiMm=hi.tolist(),stepMm=h,localNodes=len(node),boundaryNodes=len(bd),existingStaticRawInPatch=int((inside&proxy).sum()),fixedNodes=len(fixed),freeNodes=len(node)-len(fixed),allInheritedStaticRawPointsPreserved=int(proxy.sum()),staticLocalIdentityMaxMm=float(err),localIdentityTets=len(ia),exactIdentityJacobians=True,allOriginalSourceChildrenPreserved=q['allPriorChildCoverage'],refinedSourceFaces=q['hybridFaces'],pairs=len(ps),pairsAnyFree=int((w[:,1]>1e-12).sum()),pairsAllChildVerticesFree=int((w[:,0]>1e-12).sum()),zeroFreePairs=int((w[:,1]<=1e-12).sum()),quantiles=np.quantile(w[:,2],[0,.25,.5,.75,1]).tolist(),releaseReady=False)
(G/'serratus-localh3-owner1830.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
np.savez_compressed(G/'serratus-localh3-identity1830.npz',lo=lo,n=n,step=h,field=node,referenceRotation=np.eye(3),staticNodes=fixed)
