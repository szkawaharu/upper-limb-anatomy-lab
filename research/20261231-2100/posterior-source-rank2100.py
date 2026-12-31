"""Rank of actual canonical source surface interpolation operator and
owner support. Can a shared chart retain exact posterior source images
without freezing every active lattice node? Numerical conditioning
diagnostic only; exact rational and decoded audits remain mandatory."""
from pathlib import Path
import numpy as np,json,sys,hashlib
from scipy.sparse import coo_matrix
D=Path('../grid1400');G=Path('../grid2100');P=D/'shared-midpost-a135-h12-p000-m0.5-2030-stage001-parts';b=np.load(D/'shared-midpost-a135-h12-p000-m0.5-2030-stage001.npz');lo,n,h=b['lo'],b['n'],float(b['step'])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
x=np.fromfile(P/'v60DeltPost-source-mm.bin','<f8').reshape(-1,3);j,w=weights(x,lo,n,h);W=coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),len(b['field']))).tocsr()
used=np.unique(j[w>1e-12]);A=W[:,used];gram=(A.T@A).toarray();e,V=np.linalg.eigh(gram);tol=max(e)*1e-12
# Normalize columns to distinguish ill conditioning from low occupancy.
d=np.sqrt(np.diag(gram));assert np.all(d>0);B=gram/d[:,None]/d[None,:];f,U=np.linalg.eigh(B)
row={'scope':__doc__,'rows':len(x),'nodes':len(used),'normalizedEigenMin':float(f.min()),'normalizedRank':int((f>1e-12).sum()),'normalizedEigenSmallest':f[:25].tolist(),'unnormalizedRank':int((e>tol).sum()),'unnormalizedEigenSmallest':e[:25].tolist(),'condition':float(f.max()/max(f.min(),1e-30)),'columnNormRange':[float(d.min()),float(d.max())],'releaseReady':False}
null=np.flatnonzero(f<1e-12);support=np.max(np.abs(U[:,null]),axis=1) if len(null) else np.zeros(len(used));print(row);print('null support',[(int(i),float(v))for i,v in zip(used,support)if v>1e-3]);(G/'posterior-source-rank2100.json').write_text(json.dumps(row,indent=2))
