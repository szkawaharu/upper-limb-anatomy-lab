"""Numerical join smoothing trial of 85–87 candidate toward exact 87–90
guard correction derivative. Preserve source anatomical pins, exact join
and original candidate geometry outside 0.25° support. No release claim."""
import numpy as np,json,hashlib
from pathlib import Path as P
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);D=P('results');p=np.load(D/'native-trap-p90-85-87-exact.npz');qpath=D/'lower-time-final85-87-0630.npz';q=np.load(qpath);B=p['nodesWorldFloat32'];A=p['anglesDeg'];F=p['sourceFaces'];C=p['classes'];X=p['rest'];Z=B.copy();Z[:,q['index']]=q['position']
z0=np.load('/tmp/dual-trap0500/native-trap-p90-87-90-exact.npz');r=np.load('/tmp/ramp-lattice0500.npz');d=np.load('repo/research/20261230-0600/guard-final-delta0600.npz');H=z0['nodesWorldFloat32'];V=H.copy();V[:,r['index']]=r['position'];I=d['baseIndices'];z=V[:,I].copy();z.view('<u4')[:,np.searchsorted(I,d['index'])]^=d['xor'];V[:,I]=z
assert np.array_equal(B[-1],H[0])and np.array_equal(Z[-1],V[0]);low=(Z[-1].astype(float)-B[-1])-(Z[-2].astype(float)-B[-2]);high=(V[1].astype(float)-H[1])-(V[0].astype(float)-H[0]);corr=(low-high)/S;vel=N(corr)*32
ix=np.flatnonzero((vel>.03)&(C==0));print('localized',len(ix), 'max extra vel',vel.max(),flush=True)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi]
def metric(v):
 v=v.astype(float)/S;er=N(v[ee[:,1]]-v[ee[:,0]])/L[ei];ar=N(np.cross(v[ff[:,1]]-v[ff[:,0]],v[ff[:,2]]-v[ff[:,0]]))/AA[fi];return er,ar
rows=[];best=None
for span in [.125,.25,.5]:
 x=np.clip((87-A)/span,0,1);w=x*(1-x)**2;w/=w[-2];assert w[-1]==0
 for frac in [1,.75,.5,.25]:
  G=Z.copy();foridx=np.flatnonzero(w)
  for k in foridx:G[k,ix]=((G[k,ix].astype(float)/S+w[k]*frac*corr[ix])*S).astype('<f4')
  bad=0;minE=2;maxE=0;minF=2;maxF=0
  for k in foridx:
   e,f=metric(G[k]);bad+=int(((e<.5)|(e>2)).sum()+((f<.5)|(f>2)).sum());minE=min(minE,float(e.min()));maxE=max(maxE,float(e.max()));minF=min(minF,float(f.min()));maxF=max(maxF,float(f.max()))
  jump=N(((V[1].astype(float)-V[0])-(G[-1].astype(float)-G[-2]))/S*32-((H[1].astype(float)-H[0])-(B[-1].astype(float)-B[-2]))/S*32)
  row={'span':span,'fraction':frac,'changedKnots':len(foridx),'badInstances':bad,'edgeRange':[minE,maxE],'faceRange':[minF,maxF],'maxExtraVelocityJumpMmPerDeg':float(jump.max()),'maxMoveMm':float(N((G[:,ix].astype(float)-Z[:,ix].astype(float))/S).max())};rows.append(row);print(row,flush=True)
  score=(bad,float(jump.max()),row['maxMoveMm'])
  if best is None or score<best[0]:best=score,G,row
o={'scope':__doc__,'baseSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'support':ix.tolist(),'trials':rows,'best':best[2],'releaseReady':False};g=best[1];assert np.array_equal(g[-1],Z[-1])and np.array_equal(g[:,C!=0],Z[:,C!=0]);I=np.unique(np.r_[q['index'],ix]);out=D/'lower-join-smoothed0630.npz';np.savez_compressed(out,index=I,angles=A,position=g[:,I],sourceSHA=q['sourceSHA']);o['candidateSHA']=hashlib.file_digest(open(out,'rb'),'sha256').hexdigest();(D/'lower-join-smoothed0630.json').write_text(json.dumps(o,indent=2));print('BEST',best[2],o['candidateSHA'])
