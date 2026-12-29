"""Numerical continuous enclosure of intended shared-edge/vertex simplex.
Free linear chords, original analytic clavicle pin curvature envelope,
F32 rounding reserve. Fixed separating plane through common vertex or
opposite-side shared-edge normals/noncoplanarity. Conservative unresolved
classification; never treat unproved intervals as contacts or clear."""
from pathlib import Path
import itertools,numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
# Reuse exact source and derivative-bound setup without launching prior test.
src=Path('../../work0600/stage/research/20261230-0600/guard-final-cert-nonadjacent0600.py').read_text();exec(compile(src[:src.index('# Full union')],'curvature inputs','exec'))
# Build exact same affected shared adjacency pairs.
byv=[[]for _ in range(len(C))]
for i,f in enumerate(F):
 for v in f:byv[v].append(i)
ps=set()
for i in cf:
 for v in F[i]:
  for j in byv[v]:
   if i!=j:ps.add(tuple(sorted((int(i),int(j)))))
pairs=np.array(sorted(ps),int);a=F[pairs[:,0]];b=F[pairs[:,1]];same=(a[:,:,None]==b[:,None,:]);count=same.sum((1,2));assert set(count)=={1,2};ep=np.flatnonzero(count==2);vp=np.flatnonzero(count==1)
ecom=a[ep][same[ep].any(2)].reshape(-1,2);ea=a[ep][~same[ep].any(2)].reshape(-1);eb=b[ep][~same[ep].any(1)].reshape(-1)
vcom=a[vp][same[vp].any(2)].reshape(-1);va=a[vp][~same[vp].any(2)].reshape(-1,2);vb=b[vp][~same[vp].any(1)].reshape(-1,2)
def cb(u,v,du,dv):
 n=np.cross(u,v);e=N(u)*dv+N(v)*du+du*dv;return n,e
def axisproof(v0,v1,err):
 # each vector points away from common vertex, with B reversed.
 # candidate axes from nearest point to origin in convex hull of four
 # normalized midpoint directions; enumerate vertices, edges, and planes.
 # Axes need not solve closest-point optimization to be valid witnesses.
 mid=(v0+v1)*.5;un=mid/np.maximum(N(mid)[:,:,None],1e-30)
 def valid(axis):
  lens=N(axis);ax=axis/np.maximum(lens[:,None],1e-30);m=np.minimum(np.einsum('nki,ni->nk',v0,ax),np.einsum('nki,ni->nk',v1,ax))-err-EPS;return (m.min(1)>0)&(lens>1e-14)
 ok=valid(un.sum(1));rem=np.flatnonzero(~ok)
 # Incremental filtering using subsets, avoid repeatedly computing all axes.
 if not len(rem):return ok
 def tryaxis(func):
  nonlocal rem
  if not len(rem):return
  axis=func(un[rem]);l=N(axis);ax=axis/np.maximum(l[:,None],1e-30);m=np.minimum(np.einsum('nki,ni->nk',v0[rem],ax),np.einsum('nki,ni->nk',v1[rem],ax))-err[rem]-EPS;hit=(m.min(1)>0)&(l>1e-14);ok[rem[hit]]=True;rem=rem[~hit]
 for i in range(4):tryaxis(lambda x,i=i:x[:,i])
 for i,j in itertools.combinations(range(4),2):
  def seg(x,i=i,j=j):
   a=x[:,i];d=x[:,j]-a;t=np.clip(-np.sum(a*d,1)/np.maximum(np.sum(d*d,1),1e-30),0,1);return a+t[:,None]*d
  tryaxis(seg)
 for i,j,k in itertools.combinations(range(4),3):
  def plane(x,i=i,j=j,k=k):
   a=x[:,i];n=np.cross(x[:,j]-a,x[:,k]-a);return n*(np.sum(a*n,1)/np.maximum(np.sum(n*n,1),1e-30))[:,None]
  tryaxis(plane)
 return ok
def certify(v0,v1,rate,dt,select=None):
 err=rounding+rad*rate*dt*dt/8
 epick=np.arange(len(ep)) if select is None else np.flatnonzero(np.isin(ep,select));vpick=np.arange(len(vp)) if select is None else np.flatnonzero(np.isin(vp,select))
 # Edge pair: determinant nonzero throughout or opposite cross normals.
 co=ecom[epick];aa=ea[epick];bb=eb[epick];i=co[:,0];j=co[:,1];u0=v0[j]-v0[i];u1=v1[j]-v1[i];a0=v0[aa]-v0[i];a1=v1[aa]-v1[i];b0=v0[bb]-v0[i];b1=v1[bb]-v1[i]
 u=(u0+u1)*.5;a=(a0+a1)*.5;b=(b0+b1)*.5;du=N(u1-u0)/2+err[i]+err[j];da=N(a1-a0)/2+err[i]+err[aa];db=N(b1-b0)/2+err[i]+err[bb];n,dn=cb(u,a,du,da);m,dm=cb(u,b,du,db)
 dot=np.sum(n*m,1);unc=N(n)*dm+N(m)*dn+dn*dm;opp=dot+unc < -EPS*EPS
 det=np.sum(n*b,1);deterr=N(n)*db+N(b)*dn+dn*db;non=np.abs(det)>deterr+EPS**3
 safe=(opp|non)&(N(n)>dn)&(N(m)>dm);ue=ep[epick[~safe]]
 # Vertex pair: fixed separating through-shared-vertex axis; check both faces
 # nondegenerate via cross-norm enclosure as separate prerequisite.
 j=vcom[vpick];a=va[vpick];b=vb[vpick];ids=np.concatenate([a,b],1);sg=np.array([1.,1.,-1.,-1.]);h0=(v0[ids]-v0[j,None])*sg[None,:,None];h1=(v1[ids]-v1[j,None])*sg[None,:,None];de=err[ids]+err[j,None];hm=(h0+h1)*.5;hd=N(h1-h0)*.5+de;na,dna=cb(hm[:,0],hm[:,1],hd[:,0],hd[:,1]);nb,dnb=cb(hm[:,2],hm[:,3],hd[:,2],hd[:,3]);k=(N(na)>dna)&(N(nb)>dnb)
 vgood=axisproof(h0,h1,de)&k;uv=vp[vpick[~vgood]]
 return np.r_[ue,uv],len(ue),len(uv)
def native(i,j):
 if j==0:return Z[i].astype(float)/S
 if j==4:return Z[i+1].astype(float)/S
 t=j/4;v=((1-t)*Z[i].astype(float)+t*Z[i+1].astype(float))/S;r=RR[round((A[i]+t/32)*128)]['clavicle'];v[C==1]=X[C==1];v[C==2]=Rotation.from_quat(r['q']).apply(X[C==2]-np.array(r['rest'])/S)+np.array(r['p'])/S;return (v*S).astype('<f4').astype(float)/S
rows=[];out={'scope':__doc__,'sourceSHA':str(q['sourceSHA']),'candidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'roundingMm':rounding,'sharedPairs':len(pairs),'edgePairs':len(ep),'vertexPairs':len(vp),'rows':rows,'releaseReady':False}
o=Path('../../work0600/stage/research/20261230-0600/guard-final-shared-interval0530.json')
for i in range(len(A)-1):
 u,e,v=certify(Z[i].astype(float)/S,Z[i+1].astype(float)/S,rates[i],1/32);rem=set();sub=[]
 if len(u):
  for j in range(4):
   p0,ee,vv=certify(native(i,j),native(i,j+1),rates[i],1/128,u);rem.update(map(int,p0));sub.append([j,ee,vv])
 row={'interval':[float(A[i]),float(A[i+1])],'initialUnresolvedEdge':e,'initialUnresolvedVertex':v,'finalUnresolved':len(rem),'unresolvedPairs':pairs[np.array(sorted(rem),int)].tolist(),'subdivision':sub};rows.append(row)
 if i%8==0 or rem:print({k:v for k,v in row.items()if k!='unresolvedPairs'},flush=True)
 o.write_text(json.dumps(out,indent=2,default=int))
out['complete']=True;o.write_text(json.dumps(out,indent=2,default=int));print('summary',sum(x['initialUnresolvedEdge']+x['initialUnresolvedVertex']for x in rows),sum(x['finalUnresolved']for x in rows),flush=True)
