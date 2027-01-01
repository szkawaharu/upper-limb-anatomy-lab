"""New disjoint H6 source patch enclosing observed 135° clavicle lip.
Exact H24 parent interpolation; all original nonzero owner support and
outer patch boundary fixed. Existing H6/H3 patches unchanged. Research only."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid0100');tag='upper-lip-h6-base0930';seed='trap-ambient-h24-p001-w0-boneguard-neighbor'
a=np.load(D/(seed+'.npz'));lo=np.array([72.,312.,12.]);n=np.array([9,5,9]);h=6.;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;hi=node.max(0)
src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')])
j,w=weights(node,a['lo'],a['n'],24.);tw=np.rint(w*4).astype(int);assert np.array_equal(tw,w*4)
A=[[Q(float(x))for x in v]for v in a['field']];exact=[[sum(Q(int(tw[i,k]),4)*A[j[i,k]][c]for k in range(4))for c in range(3)]for i in range(len(node))];base=np.array([[float(v)for v in r]for r in exact])
X=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(D/'trap/trap-owner.u8','u1');ids=np.flatnonzero(((X>=lo)&(X<=hi)).all(1)&(C!=0));pj,pw=weights(X[ids],lo,n,h);pins=np.unique(pj[pw>0]);bd=np.flatnonzero(((node==lo)|(node==hi)).any(1));fixed=np.union1d(pins,bd);free=np.setdiff1d(np.arange(len(node)),fixed)
for fn in ['research/20261231-1800/upper135-local-h6-transfer1800.npz','research/20270101-0130/upper-contact-h3-bidirectional-b0130.npz']:
 old=np.load(fn);ol=old['lo'];oh=ol+(old['n']-1)*old['step'];assert ((hi<=ol)|(lo>=oh)).any()
assert len(ids)==549 and len(free)>0
np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=base,base=base,fixed=fixed,free=free,referenceRotation=a['referenceRotation'],ownerIds=ids)
q=dict(scope=__doc__,seed=seed,tag=tag,lo=lo.tolist(),hi=hi.tolist(),fixed=len(fixed),free=len(free),ownerPoints=len(ids),globalFieldSHA=hashlib.sha256(a['field'].tobytes()).hexdigest(),localBaseSHA=hashlib.sha256(base.tobytes()).hexdigest(),releaseReady=False)
(G/(tag+'.json')).write_text(json.dumps(q,indent=2));print(q)
