"""Disjoint second H2 middle-trapezius shoulder patch, exact unchanged H4
parent at 135, all 276 raw and 163 virtual source owners retained; in patch
365 owner points. Previous medial H2 separately preserved. No new owner."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,itertools
D=Path('../grid1400');G=Path('../grid0100');R=Path('research/20270101-1000');tag='middle-shoulder-h2-base1000';seed='middle-shoulder-gap-b0130';P=Path('research/20270101-0130')/(seed+'.npz');a=np.load(P);lo=np.array([104.,320.,24.]);hi=np.array([136.,336.,44.]);h=2.;n=((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo
src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')])
j,w=weights(node,a['lo'],a['n'],4.);tw=np.rint(w*2).astype(int);assert np.array_equal(tw,w*2)
A=[[Q(float(x))for x in v]for v in a['field']];exact=[[sum(Q(int(tw[i,k]),2)*A[j[i,k]][c]for k in range(4))for c in range(3)]for i in range(len(node))];base=np.array([[float(v)for v in r]for r in exact])
V=np.fromfile(D/'middle-canonical1430/canonical-mm.f64','<f8').reshape(-1,3);p=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-parent.bin','<u4');R0=Path('/tmp/stock-component1000/reference');w0=np.fromfile(R0/'v59TrapMiddle-weights.bin','<f4');C=np.fromfile(R0/'v59TrapMiddle-rest.bin','<f4').reshape(-1,3).astype('f8')/.00555
X=np.r_[V[w0[p]==1],C[w0==1]];sel=((X>=lo)&(X<=hi)).all(1);assert len(X)==439 and sel.sum()==365
pj,pw=weights(X[sel],lo,n,h);pins=np.unique(pj[pw>0]);bd=np.flatnonzero(((node==lo)|(node==hi)).any(1));fixed=np.union1d(pins,bd);free=np.setdiff1d(np.arange(len(node)),fixed);assert len(fixed)==901 and len(free)==782
old=np.load('research/20270101-0100/middle-trap-localh2-base0100.npz');ol=old['lo'];oh=ol+2*(old['n']-1);assert ((hi<=ol)|(lo>=oh)).any()
den=max(x.denominator for v in exact for x in v);assert all(den%x.denominator==0 for v in exact for x in v)
# Every refined Freudenthal tet is wholly contained in one coarse tetrahedron.
v0=np.indices(tuple(n-1)).reshape(3,-1).T;T=[]
for order in itertools.permutations(range(3)):
 v=np.repeat(v0[:,None,:],4,axis=1)
 for k in range(3):v[:,k+1:,:]+=np.eye(3,dtype=int)[order[k]]
 T.append(v)
T=np.concatenate(T);c=T.sum(1)//8;u=T-2*c[:,None,:];assert (u>=0).all()and(u<=2).all();order=np.argsort(-u.sum(1),axis=1,kind='stable');q=np.take_along_axis(u,order[:,None,:],axis=2);assert(q[:,:,:-1]>=q[:,:,1:]).all()
np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=base,base=base,fixed=fixed,free=free,referenceRotation=a['referenceRotation'],ownerIds=np.flatnonzero(sel))
name=tag+'-hybrid1600';(G/(name+'-integers.json')).write_text(json.dumps(dict(den=den,I=[[int(x*den)for x in v]for v in exact]),separators=(',',':')));np.savez_compressed(G/(name+'-meta.npz'),lo=lo,n=n,step=h,field=base,referenceRotation=a['referenceRotation'])
H=lambda b:hashlib.sha256(b).hexdigest();q=dict(scope=__doc__,seed=seed,globalFieldSHA=H(a['field'].tobytes()),localBaseSHA=H(base.tobytes()),integerFieldSHA=H((G/(name+'-integers.json')).read_bytes()),allFineTetsNestedExact=len(T),rawOriginalOwners=276,virtualOriginalOwners=163,ownerPointsInPatch=int(sel.sum()),fixedNodes=len(fixed),freeNodes=len(free),boundaryNodes=len(bd),lo=lo.tolist(),hi=hi.tolist(),releaseReady=False)
(R/(tag+'.json')).write_text(json.dumps(q,indent=2));print(q)
