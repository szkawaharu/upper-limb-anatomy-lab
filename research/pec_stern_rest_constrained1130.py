"""Constrained original shape restoration from independently non-self-crossing
harmonic patch. Keep the original fixed attachments and immutable source.
Only a derived rest diagnostic; requires independent surface/bone/TetGen checks."""
from pathlib import Path as P
import numpy as np,json,hashlib,collections
from scipy.optimize import linprog,minimize
from scipy.spatial import cKDTree
R=P('/tmp/v077-1100/modules');O=P('/tmp/v077-1130/stern-rest-constrained');O.mkdir(exist_ok=True)
s=(R/'pec_shared_cone1100.py').read_text();exec(compile(s[:s.index('out={}')],'shared','exec'))
s=(R/'procedural_pair_audit0700.py').read_text();exec(compile(s[:s.index("D=P('recovery1229-0700')")],'nonadj','exec'))
q=np.load('/tmp/v077-1130/stern-rest-harmonic-wide/derived-rest-harmonic.npz');X=q['originalMm'];V=q['candidateMm'];F=q['faces'];pin=q['pin'];I=q['majorIndices'];majorF=q['majorFaces'];mark=np.isin(F,I).all(1)
seed=np.flatnonzero(norm(V-X)>1e-10);initial=np.load('/tmp/v077-1100/tet-rest-repair/v60PecStern-derived-rest-candidate.npz')['candidateMm'];target=[tuple(x)for z in audit(initial,F)for x in z.get('hits',[])];assert len(target)==4
baseNon=enumerate_pairs(V[F],V[F],F,F,True);assert not any(mark[i]and mark[j]for i,j in baseNon[0]|baseNon[1]);assert not any(z.get('hits')or z.get('uncertain')for z in audit(V,F))
adj=collections.defaultdict(set)
for tri0 in F[mark]:
 for i,j in zip(tri0,np.roll(tri0,-1)):adj[int(i)].add(int(j));adj[int(j)].add(int(i))
def sepaxis(i,j):
 a,b=F[i],F[j];o=np.intersect1d(a,b);assert len(o)==1;o=int(o[0]);A=np.setdiff1d(a,[o]);B=np.setdiff1d(b,[o]);R=np.vstack([V[A]-V[o],V[o]-V[B]]);R/=norm(R)[:,None]
 # max margin with infinity-norm bounded n; linear and exact in each ray.
 res=linprog([0,0,0,-1],A_ub=np.c_[-R,np.ones(4)],b_ub=np.zeros(4),bounds=[(-1,1)]*3+[(0,2)],method='highs')
 if not res.success or res.x[-1]<1e-7:return None
 n=res.x[:3];n/=norm(n);return o,A,B,n,float(res.x[-1])
axes=[sepaxis(i,j)for i,j in target];assert all(x is not None for x in axes);print('AXES',[(x[0],x[4])for x in axes],flush=True)
rows=[];best=None;freeSet=set(seed.tolist())
for ring in range(3):
 if ring:freeSet|=set().union(*(adj[i]for i in list(freeSet)))
 free=np.array(sorted(freeSet-set(np.flatnonzero(pin).tolist())),int);affected=np.flatnonzero(np.isin(F,free).any(1));G=F[affected];e=np.unique(np.sort(G[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 q0=X[G];A0=np.cross(q0[:,1]-q0[:,0],q0[:,2]-q0[:,0]);a0=norm(A0)/2;e0=norm(X[e[:,1]]-X[e[:,0]])
 # Exact currently separated nonadjacent pairs in a conservative spatial box.
 lo=V[G].min((0,1))-2.1;hi=V[G].max((0,1))+2.1;near=np.flatnonzero(((V[F].min(1)<hi)&(V[F].max(1)>lo)).all(1))
 aa=V[G];bb=V[F[near]];pairs=[]
 for j,idx in enumerate(affected):
  p=np.flatnonzero(((aa[j].min(0)-2.1<=bb.max(1))&(aa[j].max(0)+2.1>=bb.min(1))).all(1))
  for k in p:
   o=int(near[k]);i=int(idx)
   if i==o or np.intersect1d(F[i],F[o]).size:continue
   pairs.append(tuple(sorted((i,o))))
 pairs=np.array(sorted(set(pairs)),int);gaps,ns=sat(V[F[pairs[:,0]]],V[F[pairs[:,1]]]);ok=gaps>1e-6;pairs=pairs[ok];ns=ns[ok];gaps=gaps[ok]
 # Exact fixed axis for both triangles, support margin small enough to permit motion.
 aidx=F[pairs[:,0]];bidx=F[pairs[:,1]];g0=np.minimum(gaps,.0001)
 # For all nearby shared one-vertex pairs with a well-defined separating plane,
 # preserve a subset involving changed vertices. Full geometry audit remains independent.
 shared=[]
 for i in affected:
  for j in near:
   if i>=j or len(np.intersect1d(F[i],F[j]))!=1:continue
   ax=sepaxis(i,j)
   if ax:shared.append(ax)
 shared.extend(axes)
 print('OPT_SETUP',ring,len(free),len(G),len(pairs),len(shared),flush=True)
 def decode(z):
  Y=X.copy();Y[free]+=z.reshape(-1,3);return Y
 # Source-derived valid patch intentionally differs from original 8 vertices.
 # Preserve exact fixed separating normal support, not invented origin points.
 def cons(z):
  Y=decode(z);t=Y[G];A=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);ar=norm(A)/(2*a0);er=norm(Y[e[:,1]]-Y[e[:,0]])/e0;nc=np.einsum('ij,ij->i',A,A0)/np.maximum((A0*A0).sum(1),1e-20)
  pa=np.einsum('nvi,ni->nv',Y[aidx],ns);pb=np.einsum('nvi,ni->nv',Y[bidx],ns);g=(pa[:,:,None]-pb[:,None,:]-g0[:,None,None]).ravel()
  v=[]
  for o,A,B,n,_ in shared:
   v.extend((Y[A]-Y[o])@n-1e-6);v.extend((Y[o]-Y[B])@n-1e-6)
  return np.r_[ar-.5,2-ar,er-.5,2-er,nc-.01,g,v]
 z0=(V[free]-X[free]).ravel()
 obj=lambda z:float(z@z)
 res=minimize(obj,z0,method='SLSQP',jac=lambda z:2*z,bounds=[(-1.,1.)]*len(z0),constraints=[{'type':'ineq','fun':cons}],options={'maxiter':120,'ftol':1e-10})
 row={'ring':ring,'success':bool(res.success),'message':str(res.message),'minConstraint':float(cons(res.x).min()),'movementMaxMm':float(norm(decode(res.x)-X).max()),'iterations':int(res.nit)};print('OPT_RESULT',json.dumps(row),flush=True)
 if res.success and row['minConstraint']>=-1e-8:
  Y=decode(res.x);h=audit(Y,F);hh=sum(len(z.get('hits',[]))for z in h);uu=sum(len(z.get('uncertain',[]))for z in h);n,nu,_=enumerate_pairs(Y[F],Y[F],F,F,True);t=Y[G];A=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);ar=norm(A)/(2*a0);er=norm(Y[e[:,1]]-Y[e[:,0]])/e0;row.update({'shared':hh,'sharedUnresolved':uu,'nonadjNew':len(n-baseNon[0]),'nonadjUnresolvedNew':len(nu-baseNon[1]),'areaRange':[float(ar.min()),float(ar.max())],'edgeRange':[float(er.min()),float(er.max())],'pinExact':bool(np.array_equal(Y[pin],X[pin]))})
  if not hh and not uu and not(n-baseNon[0])and not(nu-baseNon[1])and row['pinExact'] and ar.min()>=.5-1e-8 and ar.max()<=2+1e-8 and er.min()>=.5-1e-8 and er.max()<=2+1e-8:
   best=Y,row;print('SOURCE_CONSTRAINED_ACCEPT',json.dumps(row),flush=True);rows.append(row);break
 rows.append(row)
if best:
 Y,rr=best;np.savez_compressed(O/'derived-stern-constrained.npz',originalMm=X,candidateMm=Y,faces=F,majorIndices=I,majorFaces=majorF,pin=pin,sourceToCommon=q['sourceToCommon']);rr['sha']=H((O/'derived-stern-constrained.npz').read_bytes())
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'best':best[1]if best else None,'releaseReady':False},indent=2))
