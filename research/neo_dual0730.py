"""Shared exact source surface, dual conforming independent material meshes, joint neo-Hookean homotopy.
Each discretization receives half weight; shared surface exact source proxy pins. Research only, no clinical validation."""
from pathlib import Path as P
import numpy as np,json,hashlib,time
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation,Slerp
from scipy.optimize import minimize
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');s=.00555
z=np.load(D/'teresMinor-source.npz');V=z['source'];F=z['faces'];m=np.load(D/'teresMinor-bindings.npz');O=m['origin'];I=m['insertion'];pin=O|I;P0=np.flatnonzero(pin)
nodes=[V];elements=[];slices={};offset=len(V);nE=0
for variant in ['boundary','volume20']:
 q=np.load(D/'tetra'/f'{variant}-tets.npz');V0=q['nodesMm'];E0=q['elements'].astype(int);B=q['tetBoundaryIndices'];idx=q['sourceBoundaryIndices'];assert np.max(abs(V0[B]-V[idx]))<1e-8
 inter=np.setdiff1d(np.arange(len(V0)),B);mp=np.empty(len(V0),int);mp[B]=idx;mp[inter]=np.arange(offset,offset+len(inter));nodes.append(V0[inter]);offset+=len(inter);E=mp[E0];elements.append(E);slices[variant]=slice(nE,nE+len(E));nE+=len(E)
W=np.concatenate(nodes);E=np.concatenate(elements);free=np.setdiff1d(np.arange(len(W)),P0);norm=lambda a:np.linalg.norm(a,axis=-1)
dX=np.stack([W[E[:,i]]-W[E[:,0]]for i in [1,2,3]],axis=2);det0=np.linalg.det(dX);vol=abs(det0)/6;assert vol.min()>0;halfvol=vol*.5
inv=np.linalg.inv(dX);G=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=halfvol[:,None,None]*np.einsum('nik,njk->nij',G,G);rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
def area(X):return norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))/2
a0=area(V);weights=np.zeros(len(W));np.add.at(weights,F.ravel(),np.repeat(a0/3,3));edges=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);len0=norm(V[edges[:,0]]-V[edges[:,1]])
def deform(X):return np.einsum('tki,tkl->til',X[E],G)
def stat(X):
 j=np.linalg.det(deform(X));Y=X[:len(V)];ar=area(Y)/np.maximum(a0,1e-20);er=norm(Y[edges[:,0]]-Y[edges[:,1]])/np.maximum(len0,1e-20);row={'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeBad':int(((er<.5)|(er>2)).sum()),'volumes':{}}
 for k,u in slices.items():
  z=j[u];v=vol[u];bad=(z<.95)|(z>1.05);row['volumes'][k]={'nonpositive':int((z<=0).sum()),'bandOut':int(bad.sum()),'bandOutFrac':float(v[bad].sum()/v.sum()),'minJ':float(z.min()),'maxJ':float(z.max()),'totalVolumeRatio':float((z*v).sum()/v.sum())}
 return row
elev=0;p=next(x for x in json.load(open(A/'receipt.json'))['frames']if x['elev']==elev)['meta']['bones']
def rigid(a):
 Y=V.copy()
 for mask,k in [(O,'scapula'),(I,'humerus')]:
  q=p[k];rest=np.array(q['rest'])/s;pos=np.array(q['p'])/s;rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],q['q']]))([a])
  Y[mask]=rot.apply(V[mask]-rest)+rest+a*(pos-rest)
 return Y[pin]
target=np.fromfile(D/'0-teresMinor-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s;assert norm(rigid(1)-target[pin]).max()<.00004
desired=W.copy();desired[:len(V)]=target
mu=1.;bulk=100.;jfloor=.15;soft=.004*weights;pre=np.sqrt(np.maximum(K.diagonal()[free]*(mu+bulk*.06)+soft[free],1e-6));H=splu(K[free][:,free].tocsc());Kp=K[free][:,P0].tocsr()
def phi(J):
 c=np.maximum(J,jfloor);l=np.log(c);p=-mu*l+bulk*.5*l*l;pd=(-mu+bulk*l)/c;pdd=(mu+bulk-bulk*l)/(c*c);low=J<jfloor;d=J[low]-jfloor;p[low]+=pd[low]*d+.5*pdd[low]*d*d;pd[low]+=pdd[low]*d;return p,pd
X=W.copy();logs=[];t0=time.monotonic()
for a in np.linspace(.1,1.,10):
 pg=rigid(a)if a<1-1e-10 else target[pin];dp=pg-X[P0];X[free]+=H.solve(-Kp@dp);X[P0]=pg;base=X.copy();goal=W+a*(desired-W);goal[P0]=pg
 def fun(u):
  Y=base.copy();Y[free]+=u.reshape(-1,3)/pre[:,None]
  A=deform(Y);J=np.linalg.det(A);p,pd=phi(J);err=Y-goal;energy=float(np.sum(halfvol*(mu*.5*((A*A).sum((1,2))-3)+p))+.5*np.sum(soft*norm(err)**2))
  C=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2)
  P=mu*A+pd[:,None,None]*C;g=np.zeros_like(W);tmp=np.einsum('tij,tkj->tki',P,G)*halfvol[:,None,None];np.add.at(g,E.ravel(),tmp.reshape(-1,3));g+=soft[:,None]*err
  return energy,(g[free]/pre[:,None]).ravel()
 u=np.zeros(len(free)*3)
 if a<.11:
  v=np.random.default_rng(73).normal(size=u.shape);v/=np.linalg.norm(v);f,g=fun(u);h=1e-4;fd=(fun(u+h*v)[0]-fun(u-h*v)[0])/(2*h);assert abs(fd-g@v)<1e-3*max(1,abs(fd));print('gradient',fd,float(g@v),flush=True)
 res=minimize(fun,u,method='L-BFGS-B',jac=True,options={'maxiter':125 if a<1 else 300,'ftol':1e-10,'gtol':1e-5,'maxls':25,'maxcor':16})
 X=base.copy();X[free]+=res.x.reshape(-1,3)/pre[:,None];assert np.array_equal(X[P0],pg);r={'a':float(a),'iterations':int(res.nit),'converged':bool(res.success),'energy':float(res.fun),'gradientInf':float(np.max(abs(res.jac))),'metrics':stat(X),'elapsedSec':time.monotonic()-t0};logs.append(r);print(json.dumps(r),flush=True);(D/'neo-dual-progress.json').write_text(json.dumps({'scope':__doc__,'rows':logs,'releaseReady':False},indent=2))
Y=(X[:len(V)]*s).astype('<f4');Y[pin]=(target[pin]*s).astype('<f4');X[:len(V)]=Y.astype(float)/s;assert np.array_equal(Y[pin],(target[pin]*s).astype('<f4'))
Y.tofile(D/'0-minor-neo-dual.f32');np.savez_compressed(D/'0-minor-neo-dual-nodes.npz',nodesMm=X,elements=E)
r={'scope':__doc__,'rows':logs,'final':stat(X),'surfaceSHA':hashlib.sha256(Y.tobytes()).hexdigest(),'nodeSHA':hashlib.sha256((D/'0-minor-neo-dual-nodes.npz').read_bytes()).hexdigest(),'exactPins':int(pin.sum()),'releaseReady':False}
(D/'neo-dual-result.json').write_text(json.dumps(r,indent=2));print('FINAL',json.dumps(r['final']),flush=True)
