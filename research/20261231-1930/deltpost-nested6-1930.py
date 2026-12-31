"""Posterior H12→H6 warm chart, source and true humeral owners unchanged.
Exact source-conforming partition, decoded shape, signed-depth and exact
contact checks remain separate. No claim of new visible improvement."""
from pathlib import Path
import numpy as np,sys,json,hashlib
from scipy.spatial.transform import Rotation
D=Path('../grid1400');R=Path('/tmp/stock-component1000');P=Path('../grid1500/deltoid-raw');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
a=135;k='v60DeltPost';sr=json.load(open(R/'receipt.json'));rec=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==a)
f=rec['files'];X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;pr=np.fromfile(P/f'{k}-parent.bin','<u4');w=np.fromfile(R/'reference'/f['weights']['name'],'<f4');c=np.fromfile(R/'reference'/f['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;C=w[pr]==1;cv=w==1;assert C.sum()==558 and cv.sum()==235 and not(w==0).any()
seed=sys.argv[1];z=np.load(D/(seed+'.npz'));assert float(z['step'])==12.;lo=z['lo'];n=2*(z['n']-1)+1;h=6.;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo
j0,w0=weights(node,z['lo'],z['n'],12.);Y=np.einsum('ij,ijk->ik',w0,z['field'][j0]);j,w1=weights(X,lo,n,h);jc,wc=weights(c,lo,n,h);fixed=np.union1d(j[C][w1[C]>1e-12],jc[cv][wc[cv]>1e-12]);rig=pose['meta']['bones']['humerus'];rot=Rotation.from_quat(rig['q']);ref=rot.apply(node-np.asarray(rig['rest'])/S)+np.asarray(rig['p'])/S;err=float(np.max(np.abs(Y[fixed]-ref[fixed])));assert err<1e-10;Y[fixed]=ref[fixed];p=(np.einsum('ij,ijk->ik',w1,Y[j])*S).astype('<f4');assert np.array_equal(p[C],(rot.apply(X[C]-np.asarray(rig['rest'])/S)*S+np.asarray(rig['p'])).astype('<f4'));P0=(np.einsum('ij,ijk->ik',wc,Y[jc])*S).astype('<f4');Q=np.fromfile(R/pose['files'][k]['name'],'<f4').reshape(-1,3);assert np.array_equal(P0[cv],Q[cv]);tag=seed.replace('-h12-','-h6-')+'-nested1930';
if (D/(tag+'.npz')).exists():
 q=np.load(D/(tag+'.npz'));assert np.array_equal(q['field'],Y)and np.array_equal(q['position'],p)and np.array_equal(q['pinHumerus'],fixed)
else:np.savez_compressed(D/(tag+'.npz'),lo=lo,n=n,step=h,field=Y,referenceRotation=z['referenceRotation'],position=p,pinHumerus=fixed,pinTrunk=np.empty(0,int))
rp=np.einsum('ij,ijk->ik',weights(X,z['lo'],z['n'],12.)[1],z['field'][weights(X,z['lo'],z['n'],12.)[0]]);R6=np.einsum('ij,ijk->ik',w1,Y[j]);delta=float(np.max(np.abs(R6-rp)));assert delta<1e-10
q=dict(scope=__doc__,seed=seed,tag=tag,fieldSHA=H(Y.tobytes()),maxOwnerSupportRoundoffMm=err,maxRawPositionDifferenceMm=delta,sourceRawOwners=int(C.sum()),virtualOwners=int(cv.sum()),newSupportNodes=len(fixed),originalSupportNodes=len(z['pinHumerus']),nodes=len(Y),releaseReady=False);(D/(tag+'.json')).write_text(json.dumps(q,indent=2));print(q)
