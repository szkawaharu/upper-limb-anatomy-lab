"""Measured-rig smooth lower-trap rigid blend plus residual fit, with no
material constraint relaxation. Every candidate from identity to the
regularized fit is independently screened at all lattice tetrahedra.
Preserve inherited trunk raw+virtual owner nodes and no invented scapular
owner; choose best feasible soft fit, not an anatomical/release assertion."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,itertools
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
from fractions import Fraction as Q
S=.00555;G=Path('../grid0200');P=G/'lower-raw';D=Path('../grid1400');R=G/'lower-raw-rig';k='v59TrapLower';H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
h=float(sys.argv[1]);angle=float(sys.argv[2])if len(sys.argv)>2 else 135.;phase=np.array([0,0,0])
raw=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);parent=np.fromfile(P/(k+'-parent.bin'),'<u4')
s=Q(111,20000)
def canonical(v):
 a,b,c=map(lambda x:Q(float(x)),v);return (-(a+14),Q(17,10)/s+c-1341,b+72+Q(2,25)/s)
X=np.array([[float(x)for x in canonical(v)]for v in raw],'<f8');sr=json.load(open(R/'receipt.json'));r=next(p for p in sr['rawReplay']['rows']if p['angle']==angle);t=next(x for x in r['modes']if x['mode']=='smooth');b=(R/t['positions']['name']).read_bytes();assert H(b)==t['positions']['sha'];Yt=np.frombuffer(b,'<f8').reshape(-1,3)/S
w0=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');pc=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;pin=np.flatnonzero(w0[parent]==0);vp=pc[w0==0];assert (w0==1).sum()==0 and len(pin)==2055
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=')])
lo=np.floor(X.min(0)/h)*h-h;hi=np.ceil(X.max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node)
j,w=weights(X,lo,n,h);jj,ww=weights(vp,lo,n,h);fixed=np.unique(np.r_[j[pin][w[pin]>0],jj[ww>0]]);free=np.setdiff1d(np.arange(N),fixed);ia,ib=tetra_edges(n);K=graph(ia,ib,N);K2=(K@K)/np.mean(K.diagonal());M=len(ia)
rig=next(x['meta']['bones']for x in sr['poses']if x['angle']==angle)['scapula'];T=Rotation.from_rotvec(Rotation.from_quat(rig['q']).as_rotvec()*.5).as_matrix()
area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,np.median(mass[mass>0])*.05);mass=mass/mass.mean()
W=coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(X),N)).tocsr();L=W.T@diags(mass)@W;rhs=W.T@(mass[:,None]*(Yt-X))
I=np.eye(3);rows=[];best=[]
def evalJ(A):
 q=met(A);B=T.T@A;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];q.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()));return q
def valid(q):return not(q['badTets'] or q['monoBad']) and q['minSingular']>=.50005 and q['minDet']>=.50005 and q['minPlaneArea']>=.50005 and q['maxSingular']<=1.99995 and q['maxDet']<=1.99995 and q['maxPlaneArea']<=1.99995
# Physically interpretable smooth ambient blend: trunk stays fixed, motion
# progressively approaches measured scapula transform across the broad
# lower trapezius span. No new rigid insertion points are claimed.
rot=Rotation.from_quat(rig['q'])
u0=rot.apply(node-np.array(rig['rest'])/S)+np.array(rig['p'])/S-node
def report(Y,meta):
 q=evalJ(J(Y,ia,ib,h));assert valid(q);mapped=W@Y;res=mapped-Yt;fit=float(np.sqrt(np.sum(mass[:,None]*res*res)/mass.sum()))
 r=dict(**meta,fitRMSMm=fit,maxDisplacementMm=float(np.linalg.norm(mapped-X,axis=1).max()),maxTargetDifferenceMm=float(np.linalg.norm(res,axis=1).max()),**q);return r
def maxstep(Y,d):
 A=J(Y,ia,ib,h);B=J(d,ia,ib,h)
 full=evalJ(A+B)
 if valid(full):return 1.
 a,b=0.,1.
 for _ in range(18):
  mid=(a+b)/2
  if valid(evalJ(A+mid*B)):a=mid
  else:b=mid
 return a*.998
for ax in [[0,1,0],[.25,1,0],[.5,1,0],[.8,1,0],[1,1,0],[1,.6,0],[.4,1,.2]]:
 axis=np.array(ax,float);axis/=np.linalg.norm(axis);p=node@axis;s0=p[fixed].max();s1=(X@axis).max();assert s1>s0
 for stretch,power in itertools.product([.85,1.0,1.2],[.7,1.,1.5]):
  t=np.clip((p-s0)/((s1-s0)*stretch),0,1);v=t*t*(3-2*t);v=v**power;d=u0*v[:,None];d[fixed]=0;alpha=maxstep(node,d);Y=node+alpha*d;q=report(Y,dict(kind='rigidBlend',axis=list(ax),stretch=stretch,power=power,alpha=alpha));rows.append(q);best.append((q['fitRMSMm'],Y,q))
best.sort(key=lambda a:a[0]);print('blend best',[(q['fitRMSMm'],q['maxDisplacementMm'],q['alpha'],q['axis'],q['stretch'],q['power']) for _,_,q in best[:6]],flush=True)
seeds=best[:3]
# Smoothly fit only the residual beyond an already material-safe blend,
# so preserving shape does not require shrinking the main motion to rest.
for rank,(_,Y0,q0)in enumerate(seeds):
 residual=Yt-W@Y0;rhs=W.T@(mass[:,None]*residual)
 for eta,lam in itertools.product([.5,2.,8.,32.],[.25,1.,4.]):
  A=K+eta*K2+lam*L+diags(np.full(N,1e-7));fac=splu(A[free][:,free].tocsc());d=np.zeros_like(node);d[free]=fac.solve(lam*rhs[free]);alpha=maxstep(Y0,d);Y=Y0+alpha*d
  q=report(Y,dict(kind='blendResidual',seed=rank,eta=eta,weight=lam,alpha=alpha));rows.append(q);best.append((q['fitRMSMm'],Y,q));print(h,rank,eta,lam,alpha,q['fitRMSMm'],q['maxDisplacementMm'],flush=True)
best.sort(key=lambda x:x[0]);out=[]
for rank,(fit,Y,r)in enumerate(best[:3]):
 mapped=W@Y;vpmap=np.einsum('ij,ijk->ik',ww,Y[jj]);assert np.array_equal((mapped[pin]*S).astype('<f4'),(X[pin]*S).astype('<f4'))and np.array_equal((vpmap*S).astype('<f4'),(vp*S).astype('<f4'))
 name=f'lower-blend-ambient-a{angle:g}-h{h:g}-rank{rank}0200';p=D/(name+'.npz');np.savez_compressed(p,lo=lo,n=n,step=h,field=Y,referenceRotation=T,pinTrunk=fixed,rawPosition=(mapped*S).astype('<f4'));q=dict(tag=name,rank=rank,rawOwnerFloat32Exact=True,virtualOwnerFloat32Exact=True,fieldSHA=H(Y.tobytes()),fileSHA=H(p.read_bytes()),**r,releaseReady=False);out.append(q)
(G/f'lower-blend-ambient-a{angle:g}-h{h:g}-scan0200.json').write_text(json.dumps(dict(scope=__doc__,angle=angle,step=h,nodes=N,tetra=M,sourceAtlasSHA=H(raw.tobytes()),sourceFacesSHA=H(F.tobytes()),rawTrunkPins=len(pin),virtualTrunkPins=len(vp),supportNodes=len(fixed),scan=rows,best=out,seconds=time.time()-ts,releaseReady=False),indent=2));print('best',[(x['tag'],x['fitRMSMm'],x['maxDisplacementMm'],x['alpha'])for x in out])
