"""Posterior deltoid source-conforming high-angle chart. Actual high
contour attribution localized to posterior/middle deltoid, not the
upper/middle trap. Preserve inherited 558 raw/235 virtual humerus owner
point encodings; all other original weights remain source guides.
No new scapular owner, no clinical or release claim. Strong support,
actual original-weight SE(3) guide with stock soft comparison, numerical
all-plane material plus reference monotonicity then independent audits."""
from pathlib import Path
import numpy as np,json,hashlib,time,itertools,sys
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=Path('../grid1400');P=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-component1000');G=Path('../grid1900');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
a=int(sys.argv[1]);h=float(sys.argv[2]);mix=float(sys.argv[3])if len(sys.argv)>3 else .25
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=met')])
k='v60DeltPost';sr=json.load(open(R/'receipt.json'));rec=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==a);f=rec['files'];rig=pose['meta']['bones']
def rd(path,t,sha=None):
 b=path.read_bytes()
 if sha:assert H(b)==sha
 return np.frombuffer(b,t)
X=rd(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=rd(P/f'{k}-faces.bin','<u4').reshape(-1,3);par=rd(P/f'{k}-parent.bin','<u4');w=rd(R/'reference'/f['weights']['name'],'<f4',f['weights']['sha']).astype(float);c=rd(R/'reference'/f['rest']['name'],'<f4',f['rest']['sha']).reshape(-1,3).astype(float)/S;Q=rd(R/pose['files'][k]['name'],'<f4',pose['files'][k]['sha']).reshape(-1,3).astype(float)/S
C=w[par]==1;cv=w==1;assert C.sum()==558 and cv.sum()==235 and not(w==0).any()
A=rig['scapula'];B=rig['humerus'];RA=Rotation.from_quat(A['q']);RB=Rotation.from_quat(B['q']);ta=np.array(A['p'])/S-RA.apply(np.array(A['rest'])/S);tb=np.array(B['p'])/S-RB.apply(np.array(B['rest'])/S);rel=RA.inv()*RB;trans=RA.inv().apply(tb-ta);ctr=X.mean(0);om=rel.as_rotvec();th=np.linalg.norm(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;J0=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;vel=np.linalg.solve(J0,rel.apply(ctr)+trans-ctr)
def screw(X,w):
 z=w[:,None,None];M=Rotation.from_rotvec(w[:,None]*om);translation=(z*np.eye(3)+(1-np.cos(th*z))/th**2*K+(th*z-np.sin(th*z))/th**3*K2)@vel
 return RA.apply(M.apply(X-ctr)+ctr+translation)+ta
def hum(X):return RB.apply(X)+tb
skin=screw(X,w[par]);skinc=screw(c,w);guide=X+Q[par]-c[par];skin[C]=hum(X[C]);guide[C]=hum(X[C]);skinc[cv]=hum(c[cv])
want=(hum(c[cv])*S).astype('<f4');assert np.array_equal(want,(Q[cv]*S).astype('<f4'))
target=(1-mix)*skin+mix*guide;targetc=(1-mix)*skinc+mix*Q
lo=np.floor(np.r_[X,c].min(0)/h)*h-h;hi=np.ceil(np.r_[X,c].max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);j,w0=weights(X,lo,n,h);jc,wc=weights(c,lo,n,h);fixed=np.union1d(j[C][w0[C]>1e-12],jc[cv][wc[cv]>1e-12]);free=np.setdiff1d(np.arange(N),fixed);ref=hum(node);T=(RA*Rotation.from_rotvec(.5*om)).as_matrix()
def mat(j,w):return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr()
W=mat(j,w0);Wc=mat(jc,wc);area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,1e-12);mass*=1000/mass.sum()
# Soft visual target at original source points whose stock parent triangle
# is explicitly visible in the observed pointed contour. No new pins.
tip=json.load(open('research/20261231-1900/high-tip-layer1900.json'));cent=np.array([x['sourcePointMm']for r in tip['rows']if r['angle']==a for x in r['tipWitnesses']if x['muscle']==k])
if len(cent):
 from scipy.spatial import cKDTree
 d,_=cKDTree(cent).query(X);mass*=1.+1.5*np.square(np.maximum(1-d/12,0));mass*=1000/mass.sum()
ia,ib=tetra_edges(n);K0=graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();L=W.T@diags(mass)@W+Wc.T@Wc*(200/len(c));rhs0=W.T@(mass[:,None]*target)+Wc.T@targetc*(200/len(c));mu=1e-5
def assess(Y):
 Z=J(Y,ia,ib,h);m=met(Z);B0=T.T@Z;v=np.linalg.eigvalsh((B0+B0.transpose(0,2,1))*.5)[:,0];m.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()))
 p=W@Y;pc=Wc@Y;assert np.array_equal((p[C]*S).astype('<f4'),(hum(X[C])*S).astype('<f4')) and np.array_equal((pc[cv]*S).astype('<f4'),want)
 for label,P0,Q0 in [('screw',p,skin),('stock',p,guide),('virtualScrew',pc,skinc),('virtualStock',pc,Q),('target',p,target),('virtualTarget',pc,targetc)]:m[label+'RMSMm']=float(np.sqrt(np.mean(np.sum((P0-Q0)**2,axis=1))))
 return m
def good(q):return not(q['badTets']or q['monoBad'])
def project(Z):
 C0=proj(Z);v=T.T@C0;mine=np.linalg.eigvalsh((v+v.transpose(0,2,1))*.5)[:,0];k0=np.clip((.03-mine)/np.maximum(1-mine,1e-12),0,1);return C0*(1-k0[:,None,None])+T*k0[:,None,None]
score=lambda q:q['targetRMSMm']**2+.2*q['virtualTargetRMSMm']**2
best=ref.copy();
if len(sys.argv)>4:
 warm=np.load(D/(sys.argv[4]+'.npz'));assert np.array_equal(warm['lo'],lo)and np.array_equal(warm['n'],n)and np.array_equal(warm['pinHumerus'],fixed);best=warm['field'].copy();T=warm['referenceRotation'];assert np.max(np.abs(best[fixed]-ref[fixed]))<1e-10;best[fixed]=ref[fixed]
bestQ=assess(best);assert good(bestQ),bestQ;rows=[];print('seed',a,h,N,len(fixed),len(ia),bestQ,flush=True)
tag=f'deltpost-a{a}-h{h:g}-mix{mix:g}-1900'
for wt in ([.01,.05,.2,1.,3.] if len(sys.argv)>4 else [.002,.01,.05,.2,1.,3.]):
 LL=K0+wt*L+diags(np.full(N,mu));fac=splu(LL[free][:,free].tocsc());fixedTerm=LL[free][:,fixed]@ref[fixed];B0=wt*rhs0+mu*ref;Y=best.copy();dual=np.zeros((len(ia),3,3))
 for it in range(1,151):
  Z=J(Y,ia,ib,h);C0=project(Z+dual);tar=(C0-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+B0;Y[free]=fac.solve(rhs[free]-fixedTerm);Y[fixed]=ref[fixed];d=J(Y,ia,ib,h);dual+=d-C0
  if it%10==0 or it==1:
   q=assess(Y)
   if good(q)and score(q)<score(bestQ):best=Y.copy();bestQ=q
   elif q['badTets']<len(ia)*.05:
    for f0 in [.1,.25,.5,.75]:
     U=best+f0*(Y-best);U[fixed]=ref[fixed];m=assess(U)
     if good(m)and score(m)<score(bestQ):best=U;bestQ=m
   rows.append(dict(weight=wt,iteration=it,raw=q,best=bestQ))
  if it%75==0:print(a,h,wt,it,q['badTets'],q['monoBad'],bestQ['targetRMSMm'],bestQ['stockRMSMm'],bestQ['screwRMSMm'],flush=True)
 np.savez_compressed(D/(tag+'.npz'),lo=lo,n=n,step=h,field=best,referenceRotation=T,pinTrunk=np.empty(0,int),pinHumerus=fixed);(G/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,angle=a,h=h,mix=mix,rawOwners=int(C.sum()),virtualOwners=int(cv.sum()),ownerSupportNodes=len(fixed),weightsSHA=f['weights']['sha'],rows=rows,best=bestQ,fieldSHA=H(best.tobytes()),releaseReady=False),separators=(',',':')))
 if time.time()-ts>380:break
print('DONE',tag,bestQ,flush=True)
