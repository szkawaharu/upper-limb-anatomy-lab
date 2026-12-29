"""Exact F32 lattice search for one residual face at 87.53125; local
absolute edge/face constraints and exact all-97 recheck. Research only."""
from pathlib import Path as P
import numpy as np,json,hashlib,itertools
S=.00555;H=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
a=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');D=P('stage/research/20261230-0530');p=D/'ramp87-90-absolute-interp-repair0530.npz';z=np.load(p);A=a['anglesDeg'];Q=a['nodesWorldFloat32'];I=z['index'];V=z['position'].copy();F=a['sourceFaces'];C=a['classes'];X=a['rest'];N=lambda v:np.linalg.norm(v,axis=-1);assert np.array_equal(A,z['angles'])and not C[I].any()
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);t=X[F]-ctr;V0=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6
k=np.searchsorted(A,87.53125);assert A[k]==87.53125;v=Q[k].copy();v[I]=V[k];face=F[88050];assert not C[face].any()and np.isin(face,I).all();ei=np.flatnonzero(np.isin(E,face).any(1));fi=np.flatnonzero(np.isin(F,face).any(1));ee=E[ei];ff=F[fi]
def ok(w):
 w=w.astype(float)/S;er=N(w[ee[:,1]]-w[ee[:,0]])/L[ei];ar=N(np.cross(w[ff[:,1]]-w[ff[:,0]],w[ff[:,2]]-w[ff[:,0]]))/AA[fi];return (er>=.5).all()and (er<=2).all()and (ar>=.5).all()and(ar<=2).all()
choices=[(int(j),c,s)for j in face for c in range(3)for s in [-1,1]]
found=None
for n in [1,2,3]:
 for rr in itertools.combinations_with_replacement(choices,n):
  w=v.copy()
  for j,c,s in rr:w[j,c]=np.nextafter(w[j,c],np.float32(np.inf if s>0 else -np.inf),dtype=np.float32)
  if ok(w):found=rr,w;break
 if found:break
assert found
rr,w=found;V[k]=w[I];rows=[]
for i,e in enumerate(A):
 q=Q[i].copy();q[I]=V[i];assert np.array_equal(q[C!=0],Q[i,C!=0]);v=q.astype(float)/S;er=N(v[E[:,1]]-v[E[:,0]])/L;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/AA;t=v[F]-ctr;vol=float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6/V0);assert .95<=vol<=1.05 and not ((er<.5)|(er>2)).any()and not ((ar<.5)|(ar>2)).any(),(e,er.min(),er.max(),ar.min(),ar.max());rows.append({'angle':float(e),'edgeRange':[float(er.min()),float(er.max())],'faceRange':[float(ar.min()),float(ar.max())],'volume':vol})
o=D/'ramp87-90-absolute-lattice0530.npz';np.savez_compressed(o,index=I,angles=A,position=V,sourceSHA=z['sourceSHA']);r={'scope':__doc__,'priorSHA':H(p),'candidateSHA':H(o),'patch':[(87.53125,j,c,s)for j,c,s in rr],'complete':True,'absolutePass':True,'rows':rows,'releaseReady':False};(D/'absolute-lattice-proof0530.json').write_text(json.dumps(r,indent=2));print('exact local patch',rr,'97 absolute pass',H(o),flush=True)
