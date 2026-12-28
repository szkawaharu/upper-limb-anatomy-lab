"""Volumetric harmonic weight field derived from exact source-boundary proxy masks, then dual quaternion blend on all tetra nodes.
No pose fitting, no moving fixed points, no actual-motion validation."""
import numpy as np,json,hashlib
from pathlib import Path as P
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
from scipy.spatial.transform import Rotation
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');s=.00555
q=np.load(D/'teresMinor-source.npz');V=q['source'];F=q['faces'];p=np.load(D/'teresMinor-bindings.npz');O=p['origin'];I=p['insertion'];pin=O|I
R=json.load(open(A/'receipt.json'));norm=lambda a:np.linalg.norm(a,axis=-1)
def jac(X,E):return np.linalg.det(np.stack([X[E[:,i]]-X[E[:,0]]for i in [1,2,3]],axis=2))
def mul(a,b):
 a=np.asarray(a);b=np.asarray(b);av=a[...,:3];bv=b[...,:3];aw=a[...,3:4];bw=b[...,3:4]
 return np.concatenate([aw*bv+bw*av+np.cross(av,bv),aw*bw-np.sum(av*bv,axis=-1,keepdims=True)],axis=-1)
def dqs(X,w,b0,b1):
 q0=np.array(b0['q']);q1=np.array(b1['q']);t0=np.array(b0['p'])/s-Rotation.from_quat(q0).apply(np.array(b0['rest'])/s);t1=np.array(b1['p'])/s-Rotation.from_quat(q1).apply(np.array(b1['rest'])/s)
 d0=.5*mul(np.r_[t0,0.],q0);d1=.5*mul(np.r_[t1,0.],q1)
 if q0@q1<0:q1=-q1;d1=-d1
 p=(1-w[:,None])*q0+w[:,None]*q1;d=(1-w[:,None])*d0+w[:,None]*d1;n=norm(p)[:,None];p/=n;d/=n
 conj=p.copy();conj[:,:3]*=-1;return Rotation.from_quat(p).apply(X)+2*mul(d,conj)[:,:3]
def geom(X):
 t=X[F];ar=norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]))/2
 e=norm(X[edges[:,0]]-X[edges[:,1]]);return ar,e
edges=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);a0,e0=geom(V)
rows=[]
for variant in ['boundary','volume20']:
 z=np.load(D/'tetra'/f'{variant}-tets.npz');X=z['nodesMm'];E=z['elements'].astype(int);B=z['tetBoundaryIndices'];idx=z['sourceBoundaryIndices'];assert np.max(abs(X[B]-V[idx]))<1e-8
 s2t=np.empty(len(V),int);s2t[idx]=B
 tag=np.zeros(len(X),int);tag[s2t[O]]=1;tag[s2t[I]]=2;free=tag==0;fix=~free
 d=jac(X,E);vol=abs(d)/6;Xe=np.stack([X[E[:,j]]-X[E[:,0]]for j in [1,2,3]],axis=2);g0=np.linalg.inv(Xe);g=np.concatenate([-g0.sum(1)[:,None,:],g0],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(X),len(X))).tocsr()
 TE=np.unique(np.sort(E[:,[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]].reshape(-1,2),axis=1),axis=0);l=norm(X[TE[:,0]]-X[TE[:,1]])
 # Two independently formed fields; FEM can violate discrete maximum principle.
 mats={'FEM':K}
 for key,wt in [('inverseLength',1/np.maximum(l,1e-9)),('inverseLength2',1/np.maximum(l,1e-9)**2)]:
  C=coo_matrix((np.r_[wt,wt],(np.r_[TE[:,0],TE[:,1]],np.r_[TE[:,1],TE[:,0]])),shape=K.shape).tocsr();mats[key]=diags(np.asarray(C.sum(1)).ravel())-C
 for mode,L in mats.items():
  w=np.zeros(len(X));w[tag==2]=1;w[free]=spsolve(L[free][:,free],-(L[free][:,fix]@w[fix]))
  print('field',variant,mode,w.min(),w.max(),flush=True)
  if w.min()<-1e-8 or w.max()>1+1e-8:rows.append({'variant':variant,'mode':mode,'rejectedField':True,'min':float(w.min()),'max':float(w.max())});continue
  np.savez_compressed(D/f'{variant}-{mode}-volume-field.npz',weights=w)
  for fr in R['frames']:
   e=fr['elev'];b=fr['meta']['bones'];C=dqs(X,w,b['scapula'],b['humerus']);Y=C[s2t];base=np.fromfile(D/f'{e}-teresMinor-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s
   assert norm(Y[pin]-base[pin]).max()<.00004
   y=(Y*s).astype('<f4');y[pin]=(base[pin]*s).astype('<f4');C[s2t]=y.astype(float)/s
   j=jac(C,E)/d;bad=(j<.95)|(j>1.05);ar,ed=geom(C[s2t]);ar/=a0;ed/=e0
   row={'variant':variant,'mode':mode,'elev':e,'tetra':len(E),'nonpositive':int((j<=0).sum()),'minJ':float(j.min()),'maxJ':float(j.max()),'volumeBandBad':int(bad.sum()),'volumeFractionOutside':float(vol[bad].sum()/vol.sum()),'totalVolumeRatio':float((j*vol).sum()/vol.sum()),'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeBad':int(((ed<.5)|(ed>2)).sum()),'exactPins':bool(np.array_equal(y[pin],(base[pin]*s).astype('<f4')))}
   if variant=='volume20':
    f=D/f'{e}-minor-volume-{mode}.f32';f.write_bytes(y.tobytes());row['surfaceSHA']=hashlib.sha256(y.tobytes()).hexdigest();np.savez_compressed(D/f'{e}-minor-volume-{mode}-nodes.npz',nodesMm=C)
   rows.append(row);print(json.dumps(row),flush=True)
 (D/'volume-weight-dqs.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
