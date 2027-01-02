"""Compare finer aligned source support at the exact current serratus
contact parent locations. Preserve all 56,829 original static raw proxy
points. Samples use existing H12 conforming child vertices; finer
partition not yet constructed, so finer support is a diagnostic only."""
from pathlib import Path
import numpy as np,json,gzip
G=Path('../grid1830');C=G/'serratus-cut';P=G/'serratus';X=np.fromfile(C/'fresh-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(C/'cut-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(C/'cut-parents.bin','<u4');rawF=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);assert proxy.sum()==56829
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
z=np.load(G/'serratus-fresh1351830-h12.npz');lo=z['lo'];hi=lo+(z['n']-1)*float(z['step'])
L=json.load(gzip.open(G/'encoded-census/fresh-exact-base1830-ledger.json.gz'));q=next(r for r in L if r['A']=='v60DeltPost' and r['B']=='v58Serratus');pairs=np.array(q['sourceParentPairs'],int);ps=pairs[:,1];unique=np.unique(ps);order=np.argsort(pa,kind='stable');pa0=pa[order];groups=[order[np.searchsorted(pa0,p,'left'):np.searchsorted(pa0,p,'right')]for p in unique];ix=np.unique(F[np.concatenate(groups)]);rawCounts=proxy[rawF[ps]].sum(1);rows=[]
for h in [12.,6.,3.,1.5]:
 n=np.rint((hi-lo)/h).astype(int)+1;j,w=weights(X[:len(proxy)][proxy],lo,n,h);fixed=np.unique(j.ravel());ji,wi=weights(X[ix],lo,n,h);free=(wi*(~np.isin(ji,fixed))).sum(1);by={}
 for p,g in zip(unique,groups):
  # Source vertices sample exact H12 children; include fine-grid points
  # only as sampled weights; true finer cut needed before any movement.
  f=free[np.searchsorted(ix,np.unique(F[g]))];by[int(p)]=(float(f.min()),float(f.max()),float(f.mean()))
 v=np.array([by[int(p)]for p in ps]);row=dict(stepMm=h,sourceDomainNodes=int(np.prod(n)),staticSupportNodes=len(fixed),pairs=len(ps),possibleFreePairs=int((v[:,1]>1e-12).sum()),allSampledChildVerticesFree=int((v[:,0]>1e-12).sum()),zeroFreePairs=int((v[:,1]<=1e-12).sum()),rawProxyFullyStaticPairs=int((rawCounts==3).sum()),rawProxyNoStaticPairs=int((rawCounts==0).sum()),lockedDespiteNoRawStatic=int(((rawCounts==0)&(v[:,1]<=1e-12)).sum()),freeWeightQuantiles=np.quantile(v[:,2],[0,.25,.5,.75,1]).tolist(),sourceRegionMm=[X[ix].min(0).tolist(),X[ix].max(0).tolist()]);rows.append(row);print(row,flush=True)
(G/'serratus-local-support-refine1830.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2)+'\n')
