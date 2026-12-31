"""Feasibility of additional exact nested upper trapezius patch near middle
contact. Original raw owner supports + all outer patch nodes remain locked.
No geometry altered; local supports are not an optimization certificate."""
from pathlib import Path
import json,gzip,numpy as np,hashlib
D=Path('../grid1400');G=Path('../grid0100');R=Path('research/20270101-0100')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
X=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(D/'trap/trap-owner.u8','u1');a=np.load('../grid1800/upper132-local-h6-1800-source1800/source.npz');U=a['sourceMm'];F=a['faces'];p=json.load(gzip.open('research/20270101-0030/trap-split-mutual-ledger0030.json.gz'));tri=np.array([q['childA']for q in p['witnesses']]);assert len(tri)==756
origin=np.array([-48.,288.,-36.])
out=[]
for lo,hi in [(np.array([-24.,336.,60.]),np.array([24.,360.,84.])),(np.array([-24.,312.,60.]),np.array([24.,360.,84.])),(np.array([-24.,312.,60.]),np.array([24.,384.,108.]))]:
 assert np.all((lo-origin)%24==0) and np.all((hi-origin)%24==0)
 for h in [12.,6.,3.]:
  n=np.rint((hi-lo)/h+1).astype(int);nodes=np.indices(tuple(n)).reshape(3,-1).T*h+lo;bd=np.flatnonzero(((nodes==lo)|(nodes==hi)).any(1));inside=((X>=lo)&(X<=hi)).all(1);ids=np.flatnonzero(inside&(C!=0));j,w=weights(X[ids],lo,n,h);pin=np.unique(j[w>0]);fixed=np.union1d(bd,pin);free=np.setdiff1d(np.arange(len(nodes)),fixed)
  good=((U>=lo)&(U<=hi)).all(1);j,w=weights(np.clip(U,lo,hi),lo,n,h);vfree=good&np.any(np.isin(j,free)&(w>1e-12),axis=1);cnt=vfree[F[tri]].sum(1)
  out.append(dict(lo=lo.tolist(),hi=hi.tolist(),step=h,n=n.tolist(),nodes=len(nodes),outerLocked=len(bd),ownerPoints=len(ids),ownerSupport=len(pin),fixed=len(fixed),free=len(free),representativePairs=len(tri),allChildVerticesInside=int(good[F[tri]].all(1).sum()),allThreeFree=int((cnt==3).sum()),someFree=int((cnt>0).sum()),noneFree=int((cnt==0).sum())))
rec=dict(scope=__doc__,oldFreeRepresentativePairs=346,oldAllFixedRepresentativePairs=410,rows=out,releaseReady=False);(G/'upper-contact-refine-screen0100.json').write_text(json.dumps(rec,indent=2));print(json.dumps(out))
