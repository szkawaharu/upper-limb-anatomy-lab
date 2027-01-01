"""Exact unchanged H6 source chart prolongation for independent proximal H3
posterior deltoid diagnostic. No adoption of the preceding failed visible
pose; immutable comparator only, exact original raw+virtual owner support,
coarse temporary support and previous distal H3 separate. No deformation."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,itertools,json,hashlib,gzip
R=Path('research/20270101-1030');D=Path('research/20270101-0400');O=Path('../grid1030');H=lambda b:hashlib.sha256(b).hexdigest();seed='deltoid-humerus-clearance-b0400';tag='posterior-proximal-h3-base1030';z=np.load(D/(seed+'.npz'));prior=np.load(D/'deltoid-humerus-localh3-base-b0400.npz')
lo=np.array([84.,282.,48.]);hi=np.array([150.,318.,90.]);h=3.;n=((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;assert np.any(hi<prior['lo'])or np.any(lo>prior['lo']+prior['step']*(prior['n']-1))
for name in ['exact-material','exact-monotone']:
 q=json.load(open(D/(seed+'-'+name+'.json')));assert q['allPassed'] and q['fieldSHA']==H(z['field'].tobytes())
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(node,z['lo'],z['n'],6.);tw=np.rint(w*2).astype(int);assert np.array_equal(tw,w*2)
A=[[Q(float(x))for x in v]for v in z['field']];exact=[[sum(Q(int(tw[i,k]),2)*A[j[i,k]][c]for k in range(4))for c in range(3)]for i in range(len(node))];base=np.array([[float(v)for v in r]for r in exact])
# Raw/virtual source points for both coupled deltoid sheets.
raw=Path('../grid1500/deltoid-raw');P=Path('/tmp/stock-midpoint0030/reference');pins=[]
for name in ['v60DeltMid','v60DeltPost']:
 X=np.fromfile(raw/(name+'-rest64.bin'),'<f8').reshape(-1,3)/.00555;pa=np.fromfile(raw/(name+'-parent.bin'),'<u4');w0=np.fromfile(P/(name+'-weights.bin'),'<f4');V=np.fromfile(P/(name+'-rest.bin'),'<f4').reshape(-1,3).astype('f8')/.00555;C=np.r_[X[(w0[pa]==0)|(w0[pa]==1)],V[(w0==0)|(w0==1)]];sel=((C>=lo)&(C<=hi)).all(1);pins.extend(C[sel])
assert not pins # independently screened no owner points in patch
old=np.union1d(np.union1d(z['pinScapula'],z['pinHumerus']),np.setdiff1d(z['posteriorFrozenNodes'],z['locallyReleasedPosteriorNodes']))
boundary=np.flatnonzero(((node==lo)|(node==hi)).any(1));coarse=np.flatnonzero((np.isin(j,old)&(w>0)).any(1));fixed=np.union1d(boundary,coarse);free=np.setdiff1d(np.arange(len(node)),fixed)
den=max(x.denominator for v in exact for x in v);assert all(den%x.denominator==0 for v in exact for x in v)
v0=np.indices(tuple(n-1)).reshape(3,-1).T;T=[]
for order in itertools.permutations(range(3)):
 v=np.repeat(v0[:,None,:],4,axis=1)
 for k in range(3):v[:,k+1:,:]+=np.eye(3,dtype=int)[order[k]]
 T.append(v)
T=np.concatenate(T);c=T.sum(1)//8;u=T-2*c[:,None,:];assert (u>=0).all()and(u<=2).all();order=np.argsort(-u.sum(1),axis=1,kind='stable');q=np.take_along_axis(u,order[:,None,:],axis=2);assert(q[:,:,:-1]>=q[:,:,1:]).all()
np.savez_compressed(O/(tag+'.npz'),lo=lo,n=n,step=h,field=base,base=base,fixed=fixed,free=free,referenceRotation=z['referenceRotation'])
name=tag+'-hybrid1600';(O/(name+'-integers.json')).write_text(json.dumps(dict(den=den,I=[[int(x*den)for x in v]for v in exact]),separators=(',',':')));np.savez_compressed(O/(name+'-meta.npz'),lo=lo,n=n,step=h,field=base,referenceRotation=z['referenceRotation'])
g=json.load(gzip.open(R/'posterior-raw-source-targets1030.json.gz'));X=np.array([r['rawSourceMm']for r in g]);ij,ww=weights(X,lo,n,h);fw=(ww*~np.isin(ij,fixed)).sum(1);assert np.all(fw>.25)
q=dict(scope=__doc__,seed=seed,globalFieldSHA=H(z['field'].tobytes()),localBaseSHA=H(base.tobytes()),integerFieldSHA=H((O/(name+'-integers.json')).read_bytes()),allFineTetsNestedExact=len(T),nodes=len(node),fixed=len(fixed),free=len(free),boundaryNodes=len(boundary),coarseFixedSupport=len(coarse),trueOwnerPointsInPatch=0,allGuideSupportOverP25=len(fw),lo=lo.tolist(),hi=hi.tolist(),releaseReady=False)
(R/(tag+'.json')).write_text(json.dumps(q,indent=2));print(q)
