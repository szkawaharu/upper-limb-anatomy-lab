"""Localized nested H6 cube in original H24 at 132 degrees. All nearer
R2 adverse source points free in source raw ownership. Freeze every
original owner support and exact H24 boundary; no source reassignment."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid1800');H=lambda b:hashlib.sha256(b).hexdigest();a=np.load(D/'trap-intermediate-132-1500.npz');lo=a['lo']+24*np.array([4,1,1]);h=float(6);n=np.array([5]*3);node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;hi=lo+(n-1)*h
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(node,a['lo'],a['n'],24.);tw=np.rint(w*4).astype(int);assert np.array_equal(tw,w*4) and np.all(tw.sum(1)==4);A=[[Q(float(v))for v in row]for row in a['field']];exact=[[sum(Q(int(tw[i,k]),4)*A[j[i,k]][c]for k in range(4))for c in range(3)]for i in range(len(node))];base=np.array([[float(v)for v in r]for r in exact])
X=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(D/'trap/trap-owner.u8','u1');inside=((X>=lo)&(X<=hi)).all(1);bd=np.flatnonzero(((node==lo)|(node==hi)).any(1));ids=np.flatnonzero(inside&(C!=0));pj,pw=weights(X[ids],lo,n,h);pins=np.unique(pj[pw>0]);fixed=np.unique(np.r_[bd,pins]);free=np.setdiff1d(np.arange(len(node)),fixed);assert len(free)==23 and len(ids)==152
P=np.einsum('ij,ijk->ik',pw,base[pj]);ref=np.fromfile(D/'trap-intermediate-132-1500-part/trap-hi.bin','<f4').reshape(-1,3);assert np.array_equal((P*.00555).astype('<f4'),ref[ids])
raw=np.concatenate([np.load(G/f'dense-upper132-{b}-original.npz')['sourceMm']for b in ['R1','R2']]);rj,rw=weights(raw,lo,n,h);assert np.all((rw*np.isin(rj,free)).sum(1)>0)
tag='upper132-local-h6-1800';np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=base,base=base,fixed=fixed,free=free,referenceRotation=a['referenceRotation'],ownerIds=ids)
(G/'upper132-local-h6-base-rational1800.json').write_text(json.dumps([[str(v)for v in r]for r in exact],separators=(',',':')))
q=dict(scope=__doc__,cubeLo=lo.tolist(),cubeHi=hi.tolist(),localNodes=len(node),boundaryNodes=len(bd),ownerSupportNodes=len(pins),ownerPoints=len(ids),freeNodes=len(free),badPoints=len(raw),badAllHaveFreeSupport=True,globalFieldSHA=H(a['field'].tobytes()),localBaseSHA=H(base.tobytes()),releaseReady=False);(G/'upper132-local-h6-base-receipt1800.json').write_text(json.dumps(q,indent=2));print(q)
