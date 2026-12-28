"""Research: exact teres minor source 3D tetra volume-constrained material solve. Numerical continuation is not real joint motion. Fixed source-only attachment proxies are exact. No release claim."""
from pathlib import Path as P
import numpy as np,json,hashlib,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation,Slerp
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');s=.00555
Z=np.load(D/'teresMinor-source.npz');V=Z['source'];F=Z['faces']
M=np.load(D/'teresMinor-bindings.npz');origin=M['origin'];insertion=M['insertion'];pin=origin|insertion
T=np.load(D/'tetra/volume20-tets.npz');W=T['nodesMm'];E=T['elements'].astype(int);I=T['tetBoundaryIndices'].astype(int);idx=T['sourceBoundaryIndices'].astype(int)
assert len(idx)==len(V) and len(np.unique(idx))==len(V) and np.max(np.linalg.norm(W[I]-V[idx],axis=1))<1e-8
sourceToTet=np.empty(len(V),int);sourceToTet[idx]=I
Pin=sourceToTet[np.flatnonzero(pin)];free=np.setdiff1d(np.arange(len(W)),Pin);norm=lambda a:np.linalg.norm(a,axis=-1)
dX=np.stack([W[E[:,i]]-W[E[:,0]]for i in [1,2,3]],axis=2);det0=np.linalg.det(dX);vol=abs(det0)/6;assert vol.min()>0
inv=np.linalg.inv(dX);G=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',G,G);rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
def area(X):
 return norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))/2
a0=area(V);surfaceWeights=np.zeros(len(V));np.add.at(surfaceWeights,F.ravel(),np.repeat(a0/3,3))
edges=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);len0=norm(V[edges[:,0]]-V[edges[:,1]])
weights=np.zeros(len(W));weights[sourceToTet]=surfaceWeights
def deform(X):return np.einsum('tki,tkl->til',X[E],G)
def ratio(X):return np.linalg.det(deform(X))
def stat(X):
 j=ratio(X);Y=X[sourceToTet];ar=area(Y)/np.maximum(a0,1e-20);er=norm(Y[edges[:,0]]-Y[edges[:,1]])/np.maximum(len0,1e-20);bad=(j<.95)|(j>1.05)
 return {'nonpositive':int((j<=0).sum()),'volumeBandBad':int(bad.sum()),'restVolumeOutside':float(vol[bad].sum()/vol.sum()),'minJ':float(j.min()),'maxJ':float(j.max()),'totalVolumeRatio':float((j*vol).sum()/vol.sum()),'volumeLogRms':float(np.sqrt(np.average(np.log(np.maximum(j,1e-10))**2,weights=vol))),'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeBad':int(((er<.5)|(er>2)).sum())}
def projection(A,limit):
 U,d,Vh=np.linalg.svd(A);flip=np.linalg.det(U@Vh)<0;U[flip,:,2]*=-1
 log=np.log(np.maximum(d,1e-8));lo=-np.log(limit);hi=np.log(limit);l=log.min(1)-hi-1;r=log.max(1)-lo+1
 for _ in range(22):
  m=(l+r)/2;c=np.clip(log-m[:,None],lo,hi).sum(1);l=np.where(c>0,m,l);r=np.where(c>0,r,m)
 h=np.exp(np.clip(log-((l+r)/2)[:,None],lo,hi));return (U*h[:,None,:])@Vh
r=json.load(open(A/'receipt.json'))
def setup(e):
 p=next(x for x in r['frames']if x['elev']==e)['meta']['bones']
 def rigid(a):
  Y=V.copy()
  for mask,k in [(origin,'scapula'),(insertion,'humerus')]:
   q=p[k];rest=np.array(q['rest'])/s;pos=np.array(q['p'])/s
   rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],q['q']]))([a])
   Y[mask]=rot.apply(V[mask]-rest)+rest+a*(pos-rest)
  return Y[pin]
 t=(D/f'{e}-teresMinor-harmonic-dqs.f32').read_bytes();T=np.frombuffer(t,'<f4').reshape(-1,3).astype(float)/s
 assert np.max(norm(rigid(1)-T[pin]))<.00004
 return T,rigid
def solve(e,beta,limit):
 target,rigid=setup(e);sourceWeights=beta*weights;mat=K+diags(sourceWeights);solver=splu(mat[free][:,free].tocsc());cross=mat[free][:,Pin].tocsr()
 desired=W.copy();desired[sourceToTet]=target;X=W.copy();a=0.;step=.10;U=np.zeros((len(E),3,3));logs=[];best=None;t0=time.monotonic()
 def glob(Z,U,a,goal,pinGoal):
  rhs=np.zeros_like(W);b=np.einsum('tij,tkj->tki',Z-U,G)*vol[:,None,None];np.add.at(rhs,E.ravel(),b.reshape(-1,3));rhs+=sourceWeights[:,None]*goal
  Y=np.empty_like(W);Y[Pin]=pinGoal;Y[free]=solver.solve(rhs[free]-cross@pinGoal);return Y
 def positive_backtrack(base,y):
  if ratio(y).min()>.05:return y,1.
  if ratio(base).min()<=.05:return None,0.
  for f in [.5,.25,.125,.0625,.03125,.015625,.0078125,.00390625]:
   z=base+f*(y-base)
   if ratio(z).min()>.05:return z,f
  return base.copy(),0.
 predict=splu(K[free][:,free].tocsc());Kp=K[free][:,Pin].tocsr()
 while a<1-1e-10 and len(logs)<180:
  nxt=min(1,a+step);pg=rigid(nxt) if nxt<1-1e-10 else target[pin]
  goal=W+nxt*(desired-W);goal[Pin]=pg
  local=projection(deform(X),limit);Y=glob(local,np.zeros_like(U),nxt,goal,pg)
  base=X.copy();delta=pg-X[Pin];base[Pin]=pg;base[free]+=predict.solve(-Kp@delta)
  Y,f=positive_backtrack(base,Y)
  if Y is None:
   step*=.5;logs.append({'a':a,'tried':nxt,'reason':'interpolated pinned geometry requires smaller step'})
   if step<.00015:break
   continue
  X=Y;a=nxt;U*=.15
  for k in range(18 if a<1 else 150):
   X0=X.copy();Z=projection(deform(X)+U,limit);Y=glob(Z,U,a,goal,pg);X,f=positive_backtrack(X,Y)
   if X is None:X=X0;break
   U=np.clip(U+(deform(X)-Z),-2.,2.)
   if a>=1-1e-10 and k%5==0:
    z=stat(X)
    if best is None or z['volumeLogRms']<best[0]:best=(z['volumeLogRms'],X.copy(),k)
  z=stat(X);logs.append({'a':a,'step':step,'metrics':z,'elapsedSec':time.monotonic()-t0});print('progress',e,beta,a,z['minJ'],z['restVolumeOutside'],z['volumeLogRms'],flush=True)
  step=min(.15,step*1.2)
 if a>=1-1e-10:
  if best and best[0]<stat(X)['volumeLogRms']:X=best[1]
  Y=(X[sourceToTet]*s).astype('<f4');target32=(target*s).astype('<f4');Y[pin]=target32[pin];X[sourceToTet]=Y.astype(float)/s;assert np.array_equal(Y[pin],target32[pin]);z=stat(X)
  name=f'{e}-material-predict-{beta}-{limit}';Y.tofile(D/(name+'.f32'));np.savez_compressed(D/(name+'-nodes.npz'),nodesMm=X)
  return {'elev':e,'beta':beta,'limit':limit,'alpha':a,'pinCount':int(pin.sum()),'exactPins':True,'surfaceSHA':hashlib.sha256(Y.tobytes()).hexdigest(),'nodesSHA':hashlib.sha256((D/(name+'-nodes.npz')).read_bytes()).hexdigest(),'elapsedSec':time.monotonic()-t0,'result':z,'logs':logs}
 return {'elev':e,'beta':beta,'limit':limit,'alpha':a,'fixedGeometryFeasibilityUnconfirmed':True,'elapsedSec':time.monotonic()-t0,'logs':logs}
out=[]
for e in [0]:
 for beta,limit in [(.02,1.7)]:
  a=solve(e,beta,limit);out.append(a);print('RESULT',json.dumps({k:v for k,v in a.items()if k!='logs'}),flush=True);(D/'material-predict-0730.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
