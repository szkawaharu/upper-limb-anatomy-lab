"""Prepare unchanged local H3 prolongation of exact H6 shared deltoid field
near measured middle-deltoid/humerus excess. No modification yet. Fine
boundary and all raw/virtual owner support preserved; temporary fixed
nodes NOT an anatomical attachment. Full exact hybrid partition and
coupled reciprocal/actual motion tests still required."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path('../grid1400');G=Path('../grid0400');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();seed=sys.argv[1]if len(sys.argv)>1 else 'deltoid-humerus-clearance-a0400';z=np.load(D/(seed+'.npz'));assert float(z['step'])==6.;lo=np.array([162.,246.,-18.]);hi=np.array([192.,294.,12.]);h=3.;n=np.rint((hi-lo)/h).astype(int)+1;assert np.all((lo-z['lo'])%6==0)and np.all((hi-z['lo'])%6==0);assert np.all(lo>=z['lo'])and np.all(hi<=z['lo']+6*(z['n']-1))
nodes=lo+h*np.indices(tuple(n)).reshape(3,-1).T
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(nodes,z['lo'],z['n'],6.);base=np.einsum('ij,ijk->ik',w,z['field'][j]);owners=np.union1d(z['pinHumerus'],z['pinScapula']);prior=np.union1d(owners,np.setdiff1d(z['posteriorFrozenNodes'],z['locallyReleasedPosteriorNodes']))
boundary=np.flatnonzero(((nodes==lo)|(nodes==hi)).any(1));coarseFixed=np.flatnonzero((np.isin(j,prior)&(w>0)).any(1));rawpins=[];per=[]
P=D/(seed+'-parts');receipt=json.load(open(P/'receipt.json'));stock=Path('/tmp/stock-component1000/reference');sr=json.load(open(stock.parent/'receipt.json'));raw=Path('../grid1500/deltoid-raw')
for q in receipt['rows']:
 k=q['id'];st=next(x for x in sr['source']if x['id']==k);b=(stock/st['files']['weights']['name']).read_bytes();assert H(b)==st['files']['weights']['sha'];w0=np.frombuffer(b,'<f4');parent=np.fromfile(raw/(k+'-parent.bin'),'<u4');B=(P/(k+'-source-original.bin')).read_bytes();assert H(B)==q['sourceWorldOrMmSHA'];X=np.frombuffer(B,'<f8').reshape(-1,3);assert q['sourceUnits']=='atlas' and len(X)==len(parent);X=np.c_[-(X[:,0]+14),1.7/S+X[:,2]-1341,X[:,1]+72+.08/S];w1=w0[parent];U=X[(w1==0)|(w1==1)];b=(stock/st['files']['rest']['name']).read_bytes();assert H(b)==st['files']['rest']['sha'];V=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/S;Vp=V[(w0==0)|(w0==1)];C=np.vstack([U,Vp]);mask=((C>=lo-1e-10)&(C<=hi+1e-10)).all(1);C=C[mask]
 if len(C):
  jj,ww=weights(np.clip(C,lo,hi),lo,n,h);v=np.unique(jj[ww>1e-12]);rawpins.extend(v.tolist())
 else:v=[]
 per.append(dict(muscle=k,rawOwnerPoints=len(U),virtualOwnerPoints=len(Vp),withinPatch=len(C),localOwnerSupportNodes=len(v)))
ownerSupport=np.unique(np.asarray(rawpins,int));fixed=np.unique(np.r_[boundary,coarseFixed,ownerSupport]);free=np.setdiff1d(np.arange(len(nodes)),fixed)
tag='deltoid-humerus-localh3-base-b0400';np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=base,base=base,referenceRotation=z['referenceRotation'],fixed=fixed,free=free,rawVirtualOwnerSupport=ownerSupport,coarseFixedSupport=coarseFixed,boundary=boundary)
q=dict(scope=__doc__,seed=seed,tag=tag,patchLo=lo.tolist(),patchHi=hi.tolist(),nodes=len(nodes),boundaryNodes=len(boundary),coarsePriorFixedSupportNodes=len(coarseFixed),rawVirtualOwnerSupportNodes=len(ownerSupport),fixedNodes=len(fixed),freeNodes=len(free),ownerChecks=per,fieldSHA=H(base.tobytes()),releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(q,indent=2));print(q)
