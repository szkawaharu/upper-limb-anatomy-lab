"""Second H3 patch disjoint from actual H6 rib correction; inherit exact
H24 field and freeze source owner support + patch boundary. No movement."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid0100');tag='upper-contact-h3-base0100';seed='trap-ambient-h24-p001-w0-boneguard-neighbor'
a=np.load(D/(seed+'.npz'));lo=np.array([-24.,336,60]);n=np.array([17,9,9]);h=3.;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;hi=node.max(0)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(node,a['lo'],a['n'],24.);tw=np.rint(w*8).astype(int);assert np.array_equal(tw,w*8)
A=[list(map(lambda x:Q(float(x)),v))for v in a['field']];exact=[[sum(Q(int(tw[i,k]),8)*A[j[i,k]][c] for k in range(4))for c in range(3)] for i in range(len(node))];base=np.array([[float(v)for v in r]for r in exact])
X=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(D/'trap/trap-owner.u8','u1');ids=np.flatnonzero(((X>=lo)&(X<=hi)).all(1)&(C!=0));pj,pw=weights(X[ids],lo,n,h);pins=np.unique(pj[pw>0]);bd=np.flatnonzero(((node==lo)|(node==hi)).any(1));fixed=np.union1d(pins,bd);free=np.setdiff1d(np.arange(len(node)),fixed);assert len(free)==614 and len(ids)==501
old=np.load('research/20261231-1800/upper135-local-h6-transfer1800.npz');ol=old['lo'];oh=ol+(old['n']-1)*old['step'];assert ((hi<ol)|(lo>oh)).any()
np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=base,base=base,fixed=fixed,free=free,referenceRotation=a['referenceRotation'],ownerIds=ids)
(G/(tag+'.json')).write_text(json.dumps(dict(seed=seed,tag=tag,lo=lo.tolist(),hi=hi.tolist(),fixed=len(fixed),free=len(free),ownerPoints=len(ids),priorPatchLo=ol.tolist(),priorPatchHi=oh.tolist(),globalFieldSHA=hashlib.sha256(a['field'].tobytes()).hexdigest(),localBaseSHA=hashlib.sha256(base.tobytes()).hexdigest(),releaseReady=False),indent=2))
