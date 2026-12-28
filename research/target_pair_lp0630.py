"""Local relative nonworsening pair correction; research only, not accepted."""
from pathlib import Path as P
import numpy as np,json,hashlib,sys,time
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
D=P('recovery1229-0530');O=P('recovery1229-0630/target-lp');O.mkdir(exist_ok=True)
src=P('recovery1229-0600/posterior_contact_untangle2_0600.py').read_text()
# Execute exact immutable geometry and physical attachment initialization only.
exec(compile(src[:src.index('norm=lambda')].replace("O=P('recovery1229-0600/linear-untangle-contact2')","O=P('recovery1229-0630/target-lp')"),'immutable source','exec'))
norm=lambda x:np.linalg.norm(x,axis=-1)
seed=np.load('recovery1229-0630/surface/101-kv55.0-interior.npz')['nodesMm'];cb=P('recovery1229-0630/surface/101-kv55.0.f32').read_bytes()
assert H(cb)=='7c55bad4f35e577cb73c32139c334908eb545643750c838edfe6f946931b9e6d'
B=np.frombuffer(cb,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(seed[I],B[idx]) and np.array_equal(B[pin],Y[pin])
audit=json.load(open('recovery1229-0630/contact-final-pairs.json'));r=next(x for x in audit['rows']if x['sha']==H(cb))
rawToNode=np.full(len(V),-1,int);rawToNode[idx]=I
pairrows=[];anchor=[]
def unit(v):
 return v/max(norm(v),1e-30)
def axis(A,B):
 ea=A[[1,2,0]]-A;eb=B[[1,2,0]]-B
 axes=[np.cross(ea[0],ea[1]),np.cross(eb[0],eb[1])]+[np.cross(a,b)for a in ea for b in eb]
 best=(-np.inf,None)
 for n in axes:
  if norm(n)<1e-12:continue
  n=unit(n)
  for u in [n,-n]:
   gap=float((A@u).min()-(B@u).max())
   if gap>best[0]:best=(gap,u)
 return best
def add_pair(ia,ib,other=None):
 A=F[ia];An=rawToNode[A];assert (An>=0).all()
 if other is None:
  C=F[ib];Cn=rawToNode[C];assert (Cn>=0).all();baseC=Y[C]
 else:
  Cn=None;baseC=other[ib]
 gap,n=axis(Y[A],baseC)
 if gap<=1e-8:print('no prior separating axis',ia,ib,gap,flush=True);return
 margin=min(.01,gap*.4);rr=[]
 for a in An:
  if Cn is None:rr.append((np.array([a]),n[None],float((baseC@n).max()+margin)))
  else:
   for b in Cn:rr.append((np.array([a,b]),np.stack([n,-n]),margin))
 pairrows.append(rr);anchor.extend(An.tolist())
 if Cn is not None:anchor.extend(Cn.tolist())
for a in r['pairs']:
 if a['id']=='v60DeltMid':
  p=next(x for x in pose['rows']if x['id']==a['id']);D0=P('recovery1229-0430/p53');Vb=np.fromfile(D0/p['positions']['file'],'<f4').reshape(-1,3).astype(float)/s;Fb=np.fromfile(D0/p['faces']['file'],'<u4').reshape(-1,3);other=Vb[Fb]
  for i,j in a['addedPairs']:add_pair(i,j,other)
 elif a['id']=='self':
  for i,j in a['addedPairs']:add_pair(i,j)
 elif a['id']=='shared1':
  from itertools import combinations
  for i,j in a['newUnresolvedPairs']:
   A,C=F[i],F[j];p0=np.intersect1d(A,C);assert len(p0)==1;p0=int(p0[0]);A=np.setdiff1d(A,[p0]);C=np.setdiff1d(C,[p0]);rr=np.r_[Y[p0]-Y[A],Y[C]-Y[p0]];u=np.array([unit(x)for x in rr]);nn=[*u,u.sum(0)]+[u[i]+u[j]for i,j in combinations(range(4),2)];nn.extend([s0*np.cross(u[j]-u[i],u[k]-u[i])for i,j,k in combinations(range(4),3)for s0 in [-1,1]])
   nn=np.array([unit(x)for x in nn]);g=(rr@nn.T).min(0);k=g.argmax();n=nn[k];gap=g[k]
   if gap<=1e-8:continue
   margin=min(.01,gap*.4);pn=rawToNode[p0];aa=rawToNode[A];cc=rawToNode[C];assert min(pn,aa.min(),cc.min())>=0
   pairrows.append([(np.array([pn,x]),np.stack([n,-n]),margin)for x in aa]+[(np.array([x,pn]),np.stack([n,-n]),margin)for x in cc]);anchor.extend(np.r_[pn,aa,cc].tolist())
print('support groups',len(pairrows),'anchor',len(set(anchor)),flush=True)
# Exact alternate conforming tetra so candidate cannot introduce local extra volume failure there.
n2=np.load(D/'restsafe-tetra/boundary-tets.npz');I2=n2['tetBoundaryIndices'].astype(int);idx2=n2['sourceBoundaryIndices'].astype(int);m2=np.full(len(n2['nodesMm']),-1,int);m2[I2]=rawToNode[idx2];assert (m2>=0).all() and np.max(norm(W[m2]-n2['nodesMm']))<1e-7;T2=m2[n2['elements'].astype(int)]
def grad(Q,T):return np.stack([Q[T[:,i]]-Q[T[:,0]]for i in [1,2,3]],axis=2)
def det(Q,T):return np.linalg.det(grad(Q,T))
d1=det(W,T);d2=det(W,T2);J1=det(seed,T)/d1;J2=det(seed,T2)/d2
def ratio(Q,T,d):return det(Q,T)/d
FG=rawToNode[F];FG=FG[(FG>=0).all(1)];E=np.unique(np.sort(FG[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def area(Q,G):return np.cross(Q[G[:,1]]-Q[G[:,0]],Q[G[:,2]]-Q[G[:,0]])
A0=norm(area(W,FG));E0=norm(W[E[:,1]]-W[E[:,0]]);ar=norm(area(seed,FG))/A0;er=norm(seed[E[:,1]]-seed[E[:,0]])/E0
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
src=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(src[src.index('class Bone:'):src.index('rows=[]')],'Bone helper','exec'))
bones={k:Bone(fn,pose['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
Q=np.array(pose['meta']['pv']).reshape(4,4);cameraRight=unit(Q[:3,0]);minRight=float((Y[idx]@cameraRight).min())
def violations(j):return np.maximum(.95-j,0)+np.maximum(j-1.05,0)
t0=time.time();trials=[]
for ring,cap in [(0,.15),(1,.25),(2,.35)]:
 ids=np.unique(anchor)
 for _ in range(ring):ids=np.unique(np.r_[ids,T[np.isin(T,ids).any(1)].ravel(),T2[np.isin(T2,ids).any(1)].ravel()])
 ids=np.setdiff1d(ids,fixed);vmap=np.full(len(W),-1,int);vmap[ids]=np.arange(len(ids));n=len(ids);m=len(pairrows);nn=6*n+m
 row=[];col=[];data=[];rhs=[]
 def lin(ind,coef,b,slack=None):
  k=len(rhs);rhs.append(float(b));ind=np.asarray(ind);coef=np.asarray(coef)
  for ii,dd in zip(ind,coef):
   j=vmap[ii]
   if j>=0:
    for k2 in range(3):
     if dd[k2]:row.append(k);col.append(3*j+k2);data.append(float(dd[k2]))
  if slack is not None:row.append(k);col.append(6*n+slack);data.append(-1.)
 # Pair constraints A-B >= margin; slack is minimized but never accepted as proof.
 for g,rr in enumerate(pairrows):
  for v,c,b in rr:lin(v,-c,float(np.sum(seed[v]*c))-b,g)
 # Local area/edge and volume absolute/relative bands; no relaxation beyond existing seed excess.
 for Tt,d,J0 in [(T,d1,J1),(T2,d2,J2)]:
  Ti=Tt[(vmap[Tt]>=0).any(1)];sel=np.flatnonzero((vmap[Tt]>=0).any(1));u,v,w=[grad(seed,Ti)[:,:,k]for k in range(3)];g1=np.cross(v,w)/d[sel,None];g2=np.cross(w,u)/d[sel,None];g3=np.cross(u,v)/d[sel,None];gg=np.stack([-g1-g2-g3,g1,g2,g3],1)
  for ids0,coeff,j in zip(Ti,gg,J0[sel]):
   lin(ids0,coeff,max(1.05,j)-j);lin(ids0,-coeff,j-min(.95,j))
 fsel=np.flatnonzero((vmap[FG]>=0).any(1));fr=FG[fsel];u=seed[fr[:,1]]-seed[fr[:,0]];v=seed[fr[:,2]]-seed[fr[:,0]];cr=np.cross(u,v);na=cr/np.maximum(norm(cr)[:,None],1e-20);g1=np.cross(v,na)/A0[fsel,None];g2=np.cross(na,u)/A0[fsel,None];gg=np.stack([-g1-g2,g1,g2],1)
 for ids0,coeff,j in zip(fr,gg,ar[fsel]):lin(ids0,coeff,max(2,j)-j);lin(ids0,-coeff,j-min(.5,j))
 esel=np.flatnonzero((vmap[E]>=0).any(1));ed=E[esel];u=seed[ed[:,1]]-seed[ed[:,0]];g0=u/np.maximum(norm(u)[:,None],1e-20)/E0[esel,None];gg=np.stack([-g0,g0],1)
 for ids0,coeff,j in zip(ed,gg,er[esel]):lin(ids0,coeff,max(2,j)-j);lin(ids0,-coeff,j-min(.5,j))
 for i in np.intersect1d(ids,I):lin([i],[-cameraRight],float(seed[i]@cameraRight-minRight))
 # Independent bone dense affected-face samples and unchanged rest offsets.
 sid=np.r_[np.c_[ids,ids,ids],np.c_[ed,ed[:,0]],fr];bar=np.r_[np.c_[np.ones(n),np.zeros((n,2))],np.c_[np.full((len(ed),2),.5),np.zeros(len(ed))],np.full((len(fr),3),1/3)]
 dense=np.array([[i/4,j/4,1-(i+j)/4]for i in range(5)for j in range(5-i)]);sid=np.r_[sid,np.repeat(fr,len(dense),axis=0)];bar=np.r_[bar,np.tile(dense,(len(fr),1))]
 def sample(X):return (X[sid]*bar[:,:,None]).sum(1)
 S=sample(W);Z=sample(seed);boneRef={}
 for name,b in bones.items():
  rest=np.maximum(-b.signed(S,False),0);sd=b.signed(Z,True,cap+1);old=np.maximum(-sd,0)-rest;allow=rest+np.maximum(old,.1);ix=np.flatnonzero(sd+allow<=2*cap+1);g=b.grad(Z[ix]);boneRef[name]=(rest,old)
  for uid,weight,n0,sl in zip(sid[ix],bar[ix],g,sd[ix]+allow[ix]):lin(uid,-weight[:,None]*n0,sl)
 for i in range(3*n):
  q=len(rhs);rhs.append(0.);row.extend([q,q]);col.extend([i,i+3*n]);data.extend([1.,-1.])
  q=len(rhs);rhs.append(0.);row.extend([q,q]);col.extend([i,i+3*n]);data.extend([-1.,-1.])
 A=coo_matrix((data,(row,col)),shape=(len(rhs),nn)).tocsr();obj=np.r_[np.zeros(3*n),np.full(3*n,.001),np.ones(m)];bounds=[(-cap,cap)]*(3*n)+[(0,cap)]*(3*n)+[(0,None)]*m
 sol=linprog(obj,A_ub=A,b_ub=np.array(rhs),bounds=bounds,method='highs',options={'time_limit':30});print('LP',ring,n,len(rhs),str(sol.message),'slack',None if sol.x is None else float(np.sum(sol.x[6*n:])),flush=True)
 if sol.x is None:continue
 dx=sol.x[:3*n].reshape(-1,3)
 def slack(X):return [max(0,max(b-float(np.sum(X[v]*c))for v,c,b in rr))for rr in pairrows]
 baseSlack=slack(seed)
 for fac in [1.,.75,.5,.25,.1]:
  X=seed.copy();X[ids]+=fac*dx;Y32=(X[I]*s).astype('<f4');Y32[pin[idx]]=(target*s).astype('<f4')[pin[idx]];X[I]=Y32.astype(float)/s
  j1=ratio(X,T,d1);j2=ratio(X,T2,d2);va=norm(area(X,FG))/A0;ve=norm(X[E[:,1]]-X[E[:,0]])/E0
  rec={'ring':ring,'cap':cap,'fac':fac,'active':n,'baseSlack':sum(baseSlack),'slack':sum(slack(X)),'pairSlacksOver1e-6':sum(v>1e-6 for v in slack(X)),'primaryNewNeg':int(((j1<=0)&(J1>0)).sum()),'primaryWorse':int((violations(j1)>violations(J1)+1e-5).sum()),'alternateNewNeg':int(((j2<=0)&(J2>0)).sum()),'alternateWorse':int((violations(j2)>violations(J2)+1e-5).sum()),'areaWorse':int((np.maximum(.5-va,0)+np.maximum(va-2,0)>np.maximum(.5-ar,0)+np.maximum(ar-2,0)+1e-5).sum()),'edgeWorse':int((np.maximum(.5-ve,0)+np.maximum(ve-2,0)>np.maximum(.5-er,0)+np.maximum(er-2,0)+1e-5).sum()),'bone':{}}
  Z=sample(X)
  for name,b in bones.items():
   rest,old=boneRef[name];new=np.maximum(-b.signed(Z),0)-rest;rec['bone'][name]={'new':int(((new>.1)&(old<=.1)).sum()),'worse':int((new>np.maximum(.1,old)+1e-6).sum())}
  full=(Y*s).astype('<f4');full[idx]=Y32;assert np.array_equal(full[pin],(Y*s).astype('<f4')[pin]);file=O/f'r{ring}-{fac}.f32';file.write_bytes(full.tobytes());np.savez_compressed(O/f'r{ring}-{fac}-interior.npz',nodesMm=X);rec['sha']=H(file.read_bytes());rec['file']=file.name
  trials.append(rec);print(json.dumps(rec,default=lambda x:x.item()),flush=True)
  (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'trials':trials,'releaseReady':False},indent=2,default=lambda x:x.item()))
