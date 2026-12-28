"""Static volume-oriented constrained deformation research.
Preserves every original fixed raw cluster member at final pose. Numerical
homotopy is NOT actual joint motion. No bone/contact/clinical/release claim."""
import io,zipfile,json,hashlib,base64,sys,time
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
R=Path('research');OUT=Path('recovery1229-0530/volume-solve');OUT.mkdir(parents=True,exist_ok=True);s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def archive(path,sha):
 b=Path(path).read_bytes();assert H(b)==sha;return zipfile.ZipFile(io.BytesIO(b))
def get(z,n):
 k=[x for x in z.namelist()if x.rsplit('/',1)[-1]==n];assert len(k)==1,n;return z.read(k[0])
def pack(name):
 m=json.loads((R/f'v077-20261229-0500-{name}-manifest.json').read_text());a=[]
 for p in m['parts']:
  b=(R/p['name']).read_bytes();assert H(b)==p['sha256'];a.append(b)
 b=b''.join(a);assert H(b)==m['sha256'];return b
TET=archive(sys.argv[1],sys.argv[2]);SOURCE=archive(sys.argv[3],'1130c607a8446bd8e138d6a38eb9972b952d7f7ee9948fa523fc7ac23fe38e30');DIRECT=archive(sys.argv[4],'df7a2c0f157182218085b6e6591988d55ba706d2428cf078e5f1410cc29b1f39')
r=json.loads(get(SOURCE,'receipt.json'));rr=json.loads(get(DIRECT,'receipt.json'));Z=zipfile.ZipFile('recovery1229-0500/topology-source-pack.zip');iz='v60PecAbd';raw=np.load(io.BytesIO(Z.read(iz+'-link.npz')));V=raw['positionsMm'];F=raw['faces'].astype(int);mapping=raw['clusterIndices']
# Use selected independently validated tetra mesh; it may be boundary-only. Report limitation.
tn=sys.argv[5] if len(sys.argv)>5 else 'diagnostic-tets.npz';mesh=np.load(io.BytesIO(get(TET,tn)));W=mesh['nodesMm'];E=mesh['elements'].astype(int);I=mesh['tetBoundaryIndices'].astype(int);idx=mesh['sourceBoundaryIndices'].astype(int);assert len(idx)==len(V) and np.array_equal(idx,np.arange(len(V)));assert np.max(np.linalg.norm(W[I]-V,axis=1))<1e-7
dX=np.stack([W[E[:,i]]-W[E[:,0]]for i in [1,2,3]],axis=2);det0=np.linalg.det(dX);assert (abs(det0)/6>1e-12).all();inv=np.linalg.inv(dX);vol=abs(det0)/6
G=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',G,G);ir=np.broadcast_to(E[:,:,None],K0.shape).ravel();ic=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(ir,ic)),shape=(len(W),len(W))).tocsr()
def norm(x):return np.linalg.norm(x,axis=-1)
def area(X):return norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
a0=area(V);surfaceWeights=np.zeros(len(V));np.add.at(surfaceWeights,F.ravel(),np.repeat(a0/6,3))
def volume(X):
 A=X-X.mean(0);return float(np.einsum('ij,ij->i',A[F[:,0]],np.cross(A[F[:,1]],A[F[:,2]])).sum()/6)
edges=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);len0=norm(V[edges[:,0]]-V[edges[:,1]]);boundNodes=np.zeros(len(W));boundNodes[I]=surfaceWeights
def deform(X):return np.einsum('tki,tkl->til',X[E],G)
def ratio(X):return np.linalg.det(deform(X))
def stat(X):
 j=ratio(X);Y=X[I];ar=area(Y)/np.maximum(a0,1e-20);er=norm(Y[edges[:,0]]-Y[edges[:,1]])/np.maximum(len0,1e-20)
 return {'nonpositive':int((j<=0).sum()),'volumeBandBad':int(((j<.95)|(j>1.05)).sum()),'restVolumeOutside095105':float(vol[(j<.95)|(j>1.05)].sum()/vol.sum()),'minJ':float(j.min()),'maxJ':float(j.max()),'volumeRatioSurface':volume(Y)/volume(V),'volumeLogRms':float(np.sqrt(np.average(np.log(np.maximum(j,1e-10))**2,weights=vol))),'surfaceAreaBad':int(((ar<.5)|(ar>2)).sum()),'surfaceEdgeBad':int(((er<.5)|(er>2)).sum()),'surfaceAreaExcess':float((np.maximum(.5-ar,0)+np.maximum(ar-2,0)).sum())}
def project(A,kind):
 U,d,Vh=np.linalg.svd(A);flip=np.linalg.det(U@Vh)<0;U[flip,:,2]*=-1
 if kind=='arap':return U@Vh
 # Log singular-value projection onto bounded unit-determinant tensors.
 log=np.log(np.maximum(d,1e-8));lo=-np.log(1.7);hi=np.log(1.7);l=log.min(1)-hi-1;r=log.max(1)-lo+1
 for _ in range(20):
  m=(l+r)/2;c=np.clip(log-m[:,None],lo,hi).sum(1);l=np.where(c>0,m,l);r=np.where(c>0,r,m)
 h=np.exp(np.clip(log-((l+r)/2)[:,None],lo,hi));return (U*h[:,None,:])@Vh
def solve_static(target,pin,beta,kind):
 P=I[pin];free=np.setdiff1d(np.arange(len(W)),P);soft=beta*boundNodes;M=K+diags(soft,format='csr');solver=splu(M[free][:,free].tocsc());cross=M[free][:,P].tocsr()
 desired=W.copy();desired[I]=target
 def ns(x,alpha,Z,U):
  # P1 gradient, volume-weighted local/global normal equations.
  Rhs=np.zeros_like(W);b=np.einsum('tij,tkj->tki',Z-U,G)*vol[:,None,None];np.add.at(Rhs,E.ravel(),b.reshape(-1,3))
  goal=W+alpha*(desired-W);Rhs+=soft[:,None]*goal
  Y=x.copy();Y[P]=goal[P];Y[free]=solver.solve(Rhs[free]-cross@Y[P]);return Y
 X=W.copy();a=0.;step=.05;log=[];U=np.zeros((len(E),3,3));t0=time.time();best=None
 while a<1-1e-10 and len(log)<300:
  nxt=min(1.,a+step);goal=W+nxt*(desired-W);base=X.copy();base[P]=goal[P]
  z=project(deform(X),kind);Y=ns(X,nxt,z,np.zeros_like(U))
  if np.min(ratio(Y))<=1e-5:
   if np.min(ratio(base))<=1e-5:step*=.5;log.append({'a':a,'trial':nxt,'reason':'fixed homotopy needs smaller step','step':step})
   else:
    found=False
    for f in [.5,.25,.125,.0625,.03125,.015625]:
     Y2=base+f*(Y-base)
     if ratio(Y2).min()>1e-5:Y=Y2;found=True;break
    if not found:Y=base
   if step<.001:break
   if np.min(ratio(Y))<=1e-5:continue
  a=nxt;X=Y;U*=.25
  for it in range(12 if a<1 else 100):
   f=deform(X);Z=project(f+U,kind);Y=ns(X,a,Z,U);Y[P]=goal[P]
   # Only free-node line search; exact pins and positive ratios.
   if ratio(Y).min()<=1e-5:
    ok=False
    for alpha in [.5,.25,.125,.0625,.03125,.015625,.0078125]:
     W2=X+alpha*(Y-X);W2[P]=goal[P]
     if ratio(W2).min()>1e-5:Y=W2;ok=True;break
    if not ok:Y=X.copy()
   X=Y
   if kind!='arap':U=np.clip(U+(deform(X)-Z),-3.,3.)
   if a==1 and it%5==0:
    zstat=stat(X);score=zstat['volumeLogRms']; 
    if best is None or score<best[0]:best=(score,X.copy(),zstat,it)
  zstat=stat(X);log.append({'a':a,'step':step,'minJ':zstat['minJ'],'maxJ':zstat['maxJ'],'outsideFrac':zstat['restVolumeOutside095105'],'elapsed':time.time()-t0})
  print('progress',kind,beta,a,zstat['minJ'],zstat['restVolumeOutside095105'],flush=True)
  step=min(.075,step*1.15)
 if a>=1-1e-10:
  if best is not None and best[0]<stat(X)['volumeLogRms']:X=best[1]
  z=(X[I]*s).astype('<f4');target32=(target*s).astype('<f4');z[pin]=target32[pin]
  X[I]=z.astype(float)/s;assert np.array_equal(z[pin],target32[pin])
  result=stat(X);result.update(alpha=a,kind=kind,beta=beta,fixedPins=int(pin.sum()),fixedFloat32Exact=True,targetRmsMm=float(np.sqrt(np.mean(norm(X[I]-target)**2))),seconds=time.time()-t0,log=log,localVolumePass=result['volumeBandBad']==0 and result['nonpositive']==0)
  return result,z
 return {'alpha':a,'kind':kind,'beta':beta,'seconds':time.time()-t0,'log':log,'localVolumePass':False,'failure':'could not advance exact interpolated pins without inversion'},None
results=[]
for e in [93,101]:
 pose=next(x for x in r['source']if x['elev']==e);src=next(x for x in pose['rows']if x['id']==iz);wbytes=get(SOURCE,src['weights']['file'].rsplit('/',1)[-1]);assert H(wbytes)==src['weights']['sha'];weights=np.frombuffer(wbytes,'<f4');pin=(weights[mapping]==0)|(weights[mapping]==1)
 fr=next(x for x in rr['frames']if x['elev']==e);item=next(x for x in fr['local']if x['id']==iz);assert pin.sum()==item['fixedRaw'];b=get(DIRECT,f'{e}-{iz}-linear.f32');assert H(b)==item['linearSha'];target=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s
 Xt=W.copy();Xt[I]=target;Ii=np.setdiff1d(np.arange(len(W)),I);Xt[Ii]=splu(K[Ii][:,Ii].tocsc()).solve(-K[Ii][:,I]@target) if len(Ii) else Xt[Ii];row={'elev':e,'targetSha':item['linearSha'],'weightsSha':H(wbytes),'fixedRawCount':int(pin.sum()),'tetNodes':len(W),'interiorNodes':len(W)-len(I),'tetCount':len(E),'targetShape':stat(Xt),'variants':[]}
 for kind,beta in [('unit-volume',.015),('unit-volume',.06)]:
  z,mesh=solve_static(target,pin,beta,kind);row['variants'].append(z)
  if mesh is not None:
   name=f'{e}-{kind}-{beta}.f32';(OUT/name).write_bytes(mesh.tobytes());z['candidateSha']=H(mesh.tobytes());z['candidateFile']=name
  print('RESULT',json.dumps({k:v for k,v in z.items()if k!='log'}),flush=True);(OUT/'receipt-partial.json').write_text(json.dumps({'rows':results+[row],'complete':False,'releaseReady':False},indent=2))
 results.append(row);(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':results,'complete':len(results)==2,'releaseReady':False},indent=2))

