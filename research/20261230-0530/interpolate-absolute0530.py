"""Interpolate only the repair field between the seven absolute-shape
research checkpoints, use exact base native knots and preserve checkpoints.
No acceptance from sampling alone; lower-angle join and contacts pending."""
import numpy as np,json,hashlib
from pathlib import Path
S=.00555;H=lambda v:hashlib.sha256(v).hexdigest()
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('/tmp/ramp0530.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='422793bec4baebbbe17cafb48b20bdbb4d3e1e2ae2982c2a8db17148b4ec61ee';q=np.load(qpath);X=p['rest'];F=p['sourceFaces'];C=p['classes'];A=p['anglesDeg'];Q=p['nodesWorldFloat32'];idx=q['index'];V=q['position'];B=Q.copy();B[:,idx]=V
D=Path('../stage/research/20261230-0530');a0=D/'ramp87-90-absolute-seven-wide0530.npz';z=np.load(a0);assert not C[z['index']].any();I=z['index'];K=z['angles'];j=np.searchsorted(A,K);assert np.array_equal(A[j],K);D0=z['position'].astype(float)-B[j][:,I].astype(float)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);N=lambda v:np.linalg.norm(v,axis=-1);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);v=X[F]-ctr;V0=np.einsum('ij,ij->i',v[:,0],np.cross(v[:,1],v[:,2])).sum()/6
rows=[];out=[];prev=None
for k,a in enumerate(A):
 i=min(len(K)-2,int(np.searchsorted(K,a,side='right')-1));t=(a-K[i])/(K[i+1]-K[i]);d=(1-t)*D0[i]+t*D0[i+1];y=B[k].copy();y[I]=(y[I].astype(float)+d).astype('<f4');assert np.array_equal(y[C!=0],Q[k,C!=0])
 if a in K:assert np.array_equal(y[I],z['position'][np.searchsorted(K,a)])
 v=y.astype(float)/S;er=N(v[E[:,1]]-v[E[:,0]])/L;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/AA;w=v[F]-ctr;vol=float(np.einsum('ij,ij->i',w[:,0],np.cross(w[:,1],w[:,2])).sum()/6/V0);ee=np.flatnonzero((er<.5)|(er>2));ff=np.flatnonzero((ar<.5)|(ar>2));du=(y[I].astype(float)-B[k,I].astype(float))/S;row={'angle':float(a),'badEdges':ee.tolist(),'badFaces':ff.tolist(),'volume':vol,'maxRepairMm':float(N(du).max()),'maxStepMm':float(N(du-prev).max()) if prev is not None else 0};rows.append(row);out.append(y[I]);prev=du
 if len(ee)+len(ff):print(row,flush=True)
r={'scope':__doc__,'baseCandidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'sevenSHA':hashlib.file_digest(open(a0,'rb'),'sha256').hexdigest(),'rows':rows,'complete':True,'absolutePass':not any(x['badEdges']or x['badFaces'] or not .95<=x['volume']<=1.05 for x in rows),'worstStep':max(x['maxStepMm']for x in rows),'releaseReady':False};(D/'ramp-absolute-interpolation0530.json').write_text(json.dumps(r,indent=2));np.savez_compressed('/tmp/ramp-absolute-interpolated0530.npz',indices=I,angles=A,position=np.stack(out));print('summary',sum(bool(x['badEdges']or x['badFaces'])for x in rows),sum(len(x['badEdges'])+len(x['badFaces'])for x in rows),r['worstStep'],r['absolutePass'],flush=True)
