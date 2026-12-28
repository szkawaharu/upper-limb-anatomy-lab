"""Research-only geometry-derived scapula/humerus coupling. Exact original source coordinates and fixed source-only near-bone proxies, not measured anatomy. No production replacement."""
from pathlib import Path as P
import numpy as np, json, hashlib, vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.sparse import coo_matrix,diags
from scipy.sparse.csgraph import dijkstra,connected_components
from scipy.sparse.linalg import spsolve
from scipy.spatial.transform import Rotation
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural')
AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
R=json.load(open(A/'receipt.json'));assert R['complete']
helper=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
norm=lambda x:np.linalg.norm(x,axis=-1)
def bones(f):return {k:Bone(fn,f['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
def transform(B,X):return B.rot.apply(X-B.rest)+B.p
def geom(X,F,E):
 Y=X[F];N=np.cross(Y[:,1]-Y[:,0],Y[:,2]-Y[:,0]);l=norm(X[E[:,0]]-X[E[:,1]]);vol=np.einsum('ij,ij->i',Y[:,0],np.cross(Y[:,1],Y[:,2])).sum()/6
 return norm(N)/2,l,vol
def bind(X,O,I,G,E):
 # rest geodesic interpolation and positive harmonic interpolation. No pose tuning.
 d0=dijkstra(G,directed=False,indices=np.flatnonzero(O),min_only=True);d1=dijkstra(G,directed=False,indices=np.flatnonzero(I),min_only=True)
 assert np.isfinite(d0).all() and np.isfinite(d1).all()
 u=d0/np.maximum(d0+d1,1e-12);u[O]=0;u[I]=1
 weights=1/np.maximum(norm(X[E[:,0]]-X[E[:,1]]),1e-6)
 G2=coo_matrix((np.r_[weights,weights],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=G.shape).tocsr()
 L=diags(np.asarray(G2.sum(1)).ravel())-G2;free=~(O|I);v=np.zeros(len(X));v[I]=1;v[free]=spsolve(L[free][:,free],-(L[free][:,~free]@v[~free]));assert v.min()>=-1e-8 and v.max()<=1+1e-8
 return {'geo':u,'harmonic':v}
def dualquat(B0,B1,X,w):
 # two-bone normalized dual quaternion blend using global rigid transforms.
 q0=B0.rot.as_quat();q1=B1.rot.as_quat()
 def mul(a,b):
  a=np.asarray(a);b=np.asarray(b);av=a[...,:3];bv=b[...,:3];aw=a[...,3:4];bw=b[...,3:4]
  return np.concatenate([aw*bv+bw*av+np.cross(av,bv),aw*bw-np.sum(av*bv,axis=-1,keepdims=True)],axis=-1)
 def trans(B):return np.r_[B.p-B.rot.apply(B.rest),0.]
 d0=.5*mul(trans(B0),q0);d1=.5*mul(trans(B1),q1)
 if q0@q1<0:q1=-q1;d1=-d1
 p=(1-w[:,None])*q0+w[:,None]*q1;d=(1-w[:,None])*d0+w[:,None]*d1;n=norm(p)[:,None];p/=n;d/=n
 conj=p.copy();conj[:,:3]*=-1;t=2*mul(d,conj)[:,:3];return Rotation.from_quat(p).apply(X)+t
def statratio(x,a):
 rat=x/np.maximum(a,1e-12);return {'outsideHalfDouble':int(((rat<.5)|(rat>2)).sum()),'min':float(rat.min()),'p01':float(np.quantile(rat,.01)),'p99':float(np.quantile(rat,.99)),'max':float(rat.max())}
out=[]
B={f['elev']:bones(f)for f in R['frames']}
for name in ['supraspinatus','infraspinatus','teresMinor','teresMajor']:
 z=np.load(D/f'{name}-source.npz');X=z['source'];F=z['faces'];O=z['sourceScapulaCore'];I=z['sourceHumerusCore'];assert not np.any(O&I)
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);l=norm(X[E[:,0]]-X[E[:,1]])
 G=coo_matrix((np.r_[l,l],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr()
 cc,_=connected_components(G);assert cc==1,(name,cc)
 M=bind(X,O,I,G,E);sourceArea,sourceEdge,sourceVol=geom(X,F,E)
 baseBones={k:np.maximum(-b.signed(X,False),0) for k,b in B[0].items()}
 # deterministic non-posed weights saved once.
 np.savez_compressed(D/f'{name}-bindings.npz',origin=O,insertion=I,**M)
 for e,bb in B.items():
  P0=transform(bb['scapula'],X);P1=transform(bb['humerus'],X)
  for key,w in M.items():
   for method in ['lbs','dqs']:
    C=P0*(1-w[:,None])+P1*w[:,None] if method=='lbs' else dualquat(bb['scapula'],bb['humerus'],X,w)
    assert max(norm(C[O]-P0[O]).max(),norm(C[I]-P1[I]).max()) < 1e-9
    co,ce,cv=geom(C,F,E)
    r={'name':name,'elev':e,'method':key+'-'+method,'origin':int(O.sum()),'insertion':int(I.sum()),'maxFixedErrorMm':float(max(norm(C[O]-P0[O]).max(),norm(C[I]-P1[I]).max())),'area':statratio(co,sourceArea),'edge':statratio(ce,sourceEdge),'volumeRatio':float(cv/sourceVol),'bones':{}}
    for k,b in bb.items():
     depth=np.maximum(-b.signed(C),0);delta=depth-baseBones[k]
     r['bones'][k]={'maxAdditionalMm':float(delta.max()),'over.1':int((delta>.1).sum()),'newOver1':int((delta>1).sum()),'maxDepthMm':float(depth.max())}
    out.append(r)
    print(json.dumps(r),flush=True)
    # Full source topology, original rigid pins. Store world float32 for actual GPU.
    if key=='harmonic' or name=='teresMinor':
     prefix=f'{e}-{name}-{key}-{method}'
     pp=(C*s).astype('<f4');pp.tofile(D/(prefix+'.f32'))
     r['positionsSHA']=H(pp.tobytes())
    (D/'source-bind-audit.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
 print('completed',name,flush=True)
 F.astype('<u4').tofile(D/f'{name}-faces.u32')
