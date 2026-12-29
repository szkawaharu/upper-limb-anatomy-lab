"""Shape-aware finite-chord join-slope optimization over final 0.25°.
Match high-track correction derivative at 87° as closely as possible,
while retaining all anatomical pins and the exact join. Research only."""
import numpy as np,json,hashlib
from pathlib import Path as P
from scipy.optimize import least_squares
from scipy.sparse import csr_matrix
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);D=P('results');p=np.load(D/'native-trap-p90-85-87-exact.npz');qpath=D/'lower-time-final85-87-0630.npz';q=np.load(qpath);B=p['nodesWorldFloat32'];A=p['anglesDeg'];F=p['sourceFaces'];C=p['classes'];X=p['rest'];Z=B.copy();Z[:,q['index']]=q['position']
z0=np.load('/tmp/dual-trap0500/native-trap-p90-87-90-exact.npz');r=np.load('/tmp/ramp-lattice0500.npz');d=np.load('repo/research/20261230-0600/guard-final-delta0600.npz');H=z0['nodesWorldFloat32'];V=H.copy();V[:,r['index']]=r['position'];I=d['baseIndices'];z=V[:,I].copy();z.view('<u4')[:,np.searchsorted(I,d['index'])]^=d['xor'];V[:,I]=z
assert np.array_equal(Z[-1],V[0]);low=(Z[-1].astype(float)-B[-1])-(Z[-2].astype(float)-B[-2]);high=(V[1].astype(float)-H[1])-(V[0].astype(float)-H[0]);corr=(low-high)/S;vel=N(corr)*32;target=np.flatnonzero((vel>.03)&(C==0))
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));seed=target.copy()
for _ in range(2):seed=np.unique(np.r_[seed,E[np.isin(E,seed).any(1)].ravel()])
ix=seed[C[seed]==0];mv=np.full(len(X),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi];LL=L[ei];AR=AA[fi];nd=3*len(ix)
xx=np.clip((87-A)/.25,0,1);w=xx*(1-xx)**2;w/=w[-2];targetLocal=mv[target];assert (targetLocal>=0).all();targetWeight=np.ones((len(ix),3))*.005;targetWeight[targetLocal]=.5;weights=targetWeight.ravel();desired=np.zeros((len(ix),3));desired[targetLocal]=corr[target];prev=np.zeros(nd);G=Z.copy();rows=[]
for k in reversed(np.flatnonzero(w)):
 base=Z[k].astype(float)/S;goal=(w[k]*desired).ravel()
 def calc(d):
  v=base.copy();v[ix]+=d.reshape(-1,3);u=v[ee[:,1]]-v[ee[:,0]];ln=N(u);er=ln/LL;a,b,c=v[ff].transpose(1,0,2);ab=b-a;ac=c-a;cr=np.cross(ab,ac);ar=N(cr)/AR;return v,u,ln,er,ab,ac,cr,ar
 def fn(d):
  _,_,_,er,_,_,_,ar=calc(d);return np.r_[np.minimum(er-.502,0)+np.maximum(er-1.998,0),np.minimum(ar-.502,0)+np.maximum(ar-1.998,0),(d-goal)*weights,(d-prev)*.001]
 def jac(d):
  v,u,ln,er,ab,ac,cr,ar=calc(d);ge=u/np.maximum(ln[:,None],1e-24)/LL[:,None];ge*=((er<.502)|(er>1.998))[:,None];n=cr/np.maximum(N(cr)[:,None],1e-24);gb=np.cross(ac,n)/AR[:,None];gc=np.cross(n,ab)/AR[:,None];ga=-gb-gc;ms=((ar<.502)|(ar>1.998))[:,None];rs=[];cs=[];vs=[]
  def app(ids,g,off):
   ok=mv[ids]>=0
   for j in range(3):rs.extend((off+np.flatnonzero(ok)).tolist());cs.extend((mv[ids[ok]]*3+j).tolist());vs.extend(g[ok,j].tolist())
  app(ee[:,0],-ge,0);app(ee[:,1],ge,0)
  for j,g in enumerate([ga*ms,gb*ms,gc*ms]):app(ff[:,j],g,len(ee))
  off=len(ee)+len(ff);rs.extend(range(off,off+2*nd));cs.extend(list(range(nd))*2);vs.extend(weights.tolist()+[.001]*nd)
  return csr_matrix((vs,(rs,cs)),shape=(off+2*nd,nd))
 opt=least_squares(fn,np.clip(goal,-.075,.075),jac=jac,bounds=(-.075,.075),max_nfev=125,ftol=1e-10,gtol=1e-10,xtol=1e-10);delta=opt.x
 g=Z[k].copy();g[ix]=((base[ix]+delta.reshape(-1,3))*S).astype('<f4');v=g.astype(float)/S;er=N(v[ee[:,1]]-v[ee[:,0]])/LL;ar=N(np.cross(v[ff[:,1]]-v[ff[:,0]],v[ff[:,2]]-v[ff[:,0]]))/AR;G[k]=g;prev=delta;row={'angle':float(A[k]),'badEdge':int(((er<.5)|(er>2)).sum()),'badFace':int(((ar<.5)|(ar>2)).sum()),'maxMoveMm':float(N(delta.reshape(-1,3)).max()),'targetErrorMm':float(N((delta-goal).reshape(-1,3)[targetLocal]).max())};rows.append(row);print(row,flush=True)
assert np.array_equal(G[-1],Z[-1])and np.array_equal(G[:,C!=0],Z[:,C!=0]);jump=N(((V[1].astype(float)-V[0])-(G[-1].astype(float)-G[-2]))/S*32-((H[1].astype(float)-H[0])-(B[-1].astype(float)-B[-2]))/S*32);I=np.unique(np.r_[q['index'],ix]);out=D/'lower-join-optimized0630.npz';np.savez_compressed(out,index=I,angles=A,position=G[:,I],sourceSHA=q['sourceSHA']);o={'scope':__doc__,'baseSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'candidateSHA':hashlib.file_digest(open(out,'rb'),'sha256').hexdigest(),'target':target.tolist(),'support':ix.tolist(),'maxExtraJumpMmPerDeg':float(jump.max()),'beforeMaxExtraJumpMmPerDeg':float(vel.max()),'rows':rows,'releaseReady':False};(D/'lower-join-optimized0630.json').write_text(json.dumps(o,indent=2));print(o['candidateSHA'],o['maxExtraJumpMmPerDeg'],flush=True)
