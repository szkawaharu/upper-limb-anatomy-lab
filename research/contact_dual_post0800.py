"""Dual-material source teres minor, exact fixed proxies and actual stock posterior deltoid.
Contact halfspaces derive from source-rest separating axes for exact triangle pairs.
No source/pin movement, no pose/clinical/release claim. Numerical homotopy only."""
import json,time,hashlib,gzip,zipfile,io,numpy as np
from pathlib import Path as P
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation,Slerp
from scipy.optimize import minimize
R=P('research');OUT=P('test-results/v077-post-contact-0800');OUT.mkdir(parents=True,exist_ok=True)
src=(R/'stock_contact_fixed0800.py').read_text();exec(compile(src[:src.index('B={}')],'exact prior geometry loader','exec'))
# exact float64 source geometry and old pinned source fields, both material meshes.
raw=gzip.decompress((R/'cuff-0730/minor-source-rest.f64.gz').read_bytes());mm=json.load(open(R/'cuff-0730/minor-rest-manifest.json'));assert H(raw)==mm['rawSHA'];V=np.frombuffer(raw,'<f8').reshape(-1,3).copy()
assert len(V)==len(pin)==len(Y)==len(C)
fieldParts=[]
for k in meta['parts']:
 h=(R/k['name']).read_bytes();assert H(h)==k['sha256'];fieldParts.append(h)
fieldRaw=b''.join(fieldParts);assert H(fieldRaw)==meta['sha256'];zfile=zipfile.ZipFile(io.BytesIO(fieldRaw))
nodes=[V];elements=[];slices={};offset=len(V);nE=0
for variant in ['boundary','volume20']:
 q=np.load(io.BytesIO(zfile.read(f'tetra/{variant}-tets.npz')));V0=q['nodesMm'];E0=q['elements'].astype(int);BB=q['tetBoundaryIndices'];idx=q['sourceBoundaryIndices'];assert np.max(abs(V0[BB]-V[idx]))<1e-8
 inter=np.setdiff1d(np.arange(len(V0)),BB);mp=np.empty(len(V0),int);mp[BB]=idx;mp[inter]=np.arange(offset,offset+len(inter));nodes.append(V0[inter]);offset+=len(inter);E0=mp[E0];elements.append(E0);slices[variant]=slice(nE,nE+len(E0));nE+=len(E0)
W=np.concatenate(nodes);E=np.concatenate(elements);P0=np.flatnonzero(pin);free=np.setdiff1d(np.arange(len(W)),P0)
dX=np.stack([W[E[:,i]]-W[E[:,0]]for i in [1,2,3]],axis=2);det0=np.linalg.det(dX);vol=abs(det0)/6;assert vol.min()>0;halfvol=vol*.5
inv=np.linalg.inv(dX);G=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=halfvol[:,None,None]*np.einsum('nik,njk->nij',G,G);rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
def area(X):return norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))/2
a0=area(V);weights=np.zeros(len(W));np.add.at(weights,F.ravel(),np.repeat(a0/3,3));edges=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);len0=norm(V[edges[:,0]]-V[edges[:,1]])
def deform(X):return np.einsum('tki,tkl->til',X[E],G)
def stat(X):
 j=np.linalg.det(deform(X));P=X[:len(V)];ar=area(P)/np.maximum(a0,1e-20);er=norm(P[edges[:,0]]-P[edges[:,1]])/np.maximum(len0,1e-20);row={'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeBad':int(((er<.5)|(er>2)).sum()),'volumes':{}}
 for k,u in slices.items():
  v=vol[u];jj=j[u];bad=(jj<.95)|(jj>1.05);row['volumes'][k]={'nonpositive':int((jj<=0).sum()),'bandOut':int(bad.sum()),'bandOutFrac':float(v[bad].sum()/v.sum()),'minJ':float(jj.min()),'maxJ':float(jj.max()),'totalVolumeRatio':float((jj*v).sum()/v.sum())}
 return row
p=fr['meta']['bones']
def rigid(a):
 T=V.copy()
 for mask,k in [(origin,'scapula'),(ins,'humerus')]:
  q=p[k];rest=np.array(q['rest'])/s;pos=np.array(q['p'])/s;rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],q['q']]))([a]);T[mask]=rot.apply(V[mask]-rest)+rest+a*(pos-rest)
 return T[pin]
target=Y.copy();assert norm(rigid(1)-target[pin]).max()<.00004
desired=W.copy();desired[:len(V)]=target
a=next(x for x in qa['rows']if x['id']=='v60DeltPost')
Br=np.frombuffer(file(S,a['rest']),'<f4').reshape(-1,3).astype(float)/s
Bp=np.frombuffer(file(S,a['positions']),'<f4').reshape(-1,3).astype(float)/s
BF=np.frombuffer(file(S,a['faces']),'<u4').reshape(-1,3).astype(int)
assert len(Br)==len(Bp)
def pair(X):
 return enumerate_pairs(X[F],Bp[BF])
baseHits,baseUn,_=pair(Y);prevHits,prevUn,_=pair(C)
restHits,restUn,_=enumerate_pairs(V[F],Br[BF]);print('CONTACT_START',len(baseHits),len(prevHits),len(restHits),len(restUn),flush=True)
assert len(baseHits)==272 and len(prevHits)==506
def frame(T):
 x=T[:,1]-T[:,0];x/=np.maximum(norm(x)[:,None],1e-24);zz=np.cross(x,T[:,2]-T[:,0]);zz/=np.maximum(norm(zz)[:,None],1e-24);y=np.cross(zz,x)
 return np.stack((x,y,zz),axis=2)
def axes_all(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);cr=np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3)
 ax=np.concatenate([na[:,None],nb[:,None],cr],1);ln=norm(ax);ax/=np.maximum(ln[:,:,None],1e-30)
 pa=np.einsum('nvi,nki->nkv',A,ax);pb=np.einsum('nvi,nki->nkv',B,ax)
 ga=pa.min(2)-pb.max(2);gb=pb.min(2)-pa.max(2);d=np.maximum(ga,gb);d[ln<1e-10]=-np.inf
 ax*=np.where(ga>=gb,1.,-1.)[:,:,None]
 return d,ax
planes={};unknown=set();infeas=set();degenerate=set()
def add(U,X):
 U=sorted(set(U)-set(planes)-unknown-infeas-degenerate)
 if not U:return
 ij=np.asarray(U,int);i=ij[:,0];j=ij[:,1];A=V[F[i]];B=Br[BF[j]];J=Bp[BF[j]]
 dr,nr=axes_all(A,B);Rot=frame(J)@np.transpose(frame(B),(0,2,1));n1=np.einsum('nij,nkj->nki',Rot,nr)
 dP=np.einsum('nvi,nki->nkv',J,n1).max(2)
 pX=np.einsum('nvi,nki->nkv',X[F[i]],n1)
 valid=dr>1e-7
 pinned=pin[F[i]]
 pinDist=np.einsum('nvi,nki->nkv',target[F[i]],n1)-dP[:,:,None]
 valid&=np.all((pinDist>=-1e-8)|(~pinned[:,None,:]),axis=2)
 dp=pX.min(2)-dP;dp[~valid]=-np.inf
 best=dp.argmax(1)
 for k,(a,b) in enumerate(U):
  if np.max(dr[k])<=1e-7:unknown.add((a,b));continue
  if not valid[k].any():infeas.add((a,b));continue
  ix=best[k];n0=nr[k,ix];n=n1[k,ix]
  if abs(norm(n)-1)>1e-5:degenerate.add((a,b));continue
  planes[(a,b)]=(n0,n)
def constraint_data(a):
 ij=np.array(sorted(planes),int)
 if not len(ij):return (np.zeros((0,),int),np.zeros((0,3)),np.zeros(0),np.zeros(0))
 nr=np.stack([planes[tuple(i)][0]for i in ij]);np1=np.stack([planes[tuple(i)][1]for i in ij]);n=(1-a)*nr+a*np1;n/=np.maximum(norm(n)[:,None],1e-30)
 j=ij[:,1];Bp0=(1-a)*Br[BF[j]]+a*Bp[BF[j]];b=np.einsum('nvi,ni->nv',Bp0,n).max(1)+.001*a
 ids=F[ij[:,0]].ravel();ns=np.repeat(n,3,axis=0);bs=np.repeat(b,3);count=np.bincount(ids,minlength=len(W));w=weights[ids]/np.maximum(count[ids],1)
 return ids,ns,bs,w
add(baseHits|prevHits,C)
print('CONTACT_CONSTRAINTS',len(planes),'noRestPlane',len(unknown),'pinInfeasible',len(infeas),'degenerate',len(degenerate),flush=True)
mu=1.;bulk=100.;jfloor=.15;soft=.004*weights;pre=np.sqrt(np.maximum(K.diagonal()[free]*(mu+bulk*.06)+soft[free]+weights[free]*30,1e-6));Hf=splu(K[free][:,free].tocsc());Kp=K[free][:,P0].tocsr()
def phi(J):
 c=np.maximum(J,jfloor);l=np.log(c);p=-mu*l+bulk*.5*l*l;pd=(-mu+bulk*l)/c;pdd=(mu+bulk-bulk*l)/(c*c);lo=J<jfloor;d=J[lo]-jfloor;p[lo]+=pd[lo]*d+.5*pdd[lo]*d*d;pd[lo]+=pdd[lo]*d;return p,pd
X=W.copy();logs=[];t0=time.monotonic()
def run(a,X,kc,maxiter,phase,predict):
 pg=rigid(a)if a<1-1e-10 else target[pin]
 if predict:
  dp=pg-X[P0];X[free]+=Hf.solve(-Kp@dp);X[P0]=pg
 base=X.copy();goal=W+a*(desired-W);goal[P0]=pg;ids,ns,bs,w=constraint_data(a)
 def fun(u):
  Y=base.copy();Y[free]+=u.reshape(-1,3)/pre[:,None];A=deform(Y);J=np.linalg.det(A);p,pd=phi(J);err=Y-goal
  gap=np.maximum(bs-np.einsum('ij,ij->i',Y[ids],ns),0);energy=float(np.sum(halfvol*(mu*.5*((A*A).sum((1,2))-3)+p))+.5*np.sum(soft*norm(err)**2)+.5*kc*np.sum(w*gap**2))
  C=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);P=mu*A+pd[:,None,None]*C;g=np.zeros_like(W);tmp=np.einsum('tij,tkj->tki',P,G)*halfvol[:,None,None];np.add.at(g,E.ravel(),tmp.reshape(-1,3));g+=soft[:,None]*err;np.add.at(g,ids,-kc*w[:,None]*gap[:,None]*ns)
  return energy,(g[free]/pre[:,None]).ravel()
 u=np.zeros(len(free)*3)
 if a<.11:
  v=np.random.default_rng(80).normal(size=u.shape);v/=np.linalg.norm(v);f,g=fun(u);h=1e-4;fd=(fun(u+h*v)[0]-fun(u-h*v)[0])/(2*h);assert abs(fd-g@v)<1e-3*max(1,abs(fd));print('GRADIENT',fd,float(g@v),flush=True)
 res=minimize(fun,u,method='L-BFGS-B',jac=True,options={'maxiter':maxiter,'ftol':1e-10,'gtol':1e-5,'maxls':25,'maxcor':16})
 X=base.copy();X[free]+=res.x.reshape(-1,3)/pre[:,None];assert np.array_equal(X[P0],pg)
 cv=np.maximum(bs-np.einsum('ij,ij->i',X[ids],ns),0)
 r={'a':float(a),'phase':phase,'kc':kc,'iterations':int(res.nit),'converged':bool(res.success),'energy':float(res.fun),'gradientInf':float(np.max(abs(res.jac))),'metrics':stat(X),'planes':len(planes),'violatedRows':int((cv>1e-6).sum()),'maxPlaneViolation':float(cv.max())if len(cv)else 0.,'elapsedSec':time.monotonic()-t0}
 if a==1:
  h,u,_=pair(X[:len(V)]);r['posteriorPairs']=len(h);r['posteriorUnresolved']=len(u);r['newVersusDQS']=len(h-baseHits);r['newVersusRestCluster']=len(h-restHits)
 logs.append(r);print('RESULT',json.dumps(r),flush=True);return X
for a in np.linspace(.1,1.,10):
 X=run(a,X,40.,100 if a<1 else 220,'homotopy',True)
for i,kc in enumerate([120.,400.,1000.]):
 h,u,_=pair(X[:len(V)]);add(h,X[:len(V)]);X=run(1.,X,kc,240,'active'+str(i),False)
S0=(X[:len(V)]*s).astype('<f4');S0[pin]=(target[pin]*s).astype('<f4');X[:len(V)]=S0.astype(float)/s
assert np.array_equal(S0[pin],(target[pin]*s).astype('<f4'))
h,u,_=pair(X[:len(V)]);S0.tofile(OUT/'minor-post-contact-0.f32');np.savez_compressed(OUT/'minor-post-contact-0-nodes.npz',nodesMm=X,elements=E)
report={'scope':__doc__,'sourceRestPosteriorPairs':len(restHits),'sourceRestPosteriorUnresolved':len(restUn),'DQSposteriorPairs':len(baseHits),'previousDualPosteriorPairs':len(prevHits),'planePairs':len(planes),'noRestPlanePairs':sorted(unknown),'pinInfeasiblePairs':sorted(infeas),'degeneratePairs':sorted(degenerate),'rows':logs,'final':stat(X),'finalPosteriorPairs':len(h),'finalPosteriorUnresolved':len(u),'newVersusDQS':len(h-baseHits),'newVersusRestCluster':len(h-restHits),'exactPins':int(pin.sum()),'surfaceSHA':H(S0.tobytes()),'nodesSHA':H((OUT/'minor-post-contact-0-nodes.npz').read_bytes()),'releaseReady':False}
(OUT/'receipt.json').write_text(json.dumps(report,indent=2));print('FINAL',json.dumps({k:v for k,v in report.items()if k not in ['rows','noRestPlanePairs','pinInfeasiblePairs','degeneratePairs']}),flush=True)
