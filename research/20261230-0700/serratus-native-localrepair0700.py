"""Exact native serratus endpoint shape repair at 86/87, original research
support classes unchanged. Do not infer new attachments."""
import numpy as np,json,hashlib
from pathlib import Path
from scipy.optimize import least_squares
from scipy.sparse import csr_matrix
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();D=Path('../results')
rows=[]
for ang,method in [(87,'geodesic'),(86,'harmonic')]:
 p=D/f'serratus-static-{method}-{ang}0700.npz';q=np.load(p);X=q['restF32'].astype(float)/S;F=q['faces'].astype(int);C=q['classes'];B=q['positionsF32'];Y=B.astype(float)/S;E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);t=X[F]-ctr;V0=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6
 def metric(v):
  v=v.astype(float)/S;er=N(v[E[:,1]]-v[E[:,0]])/L;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/AA;t=v[F]-ctr;vol=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6/V0;return er,ar,float(vol)
 bad=lambda v:(v<.5)|(v>2);e,a,_=metric(B);seed=set(E[bad(e)].ravel())|set(F[bad(a)].ravel())
 for k in range(2):seed.update(E[np.isin(E,list(seed)).any(1)].ravel())
 ix=np.array(sorted(i for i in seed if C[i]==0),int);mv=np.full(len(X),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi];LL=L[ei];AR=AA[fi];nd=3*len(ix)
 def calc(d):
  v=Y.copy();v[ix]+=d.reshape(-1,3);u=v[ee[:,1]]-v[ee[:,0]];ln=N(u);er=ln/LL;a,b,c=v[ff].transpose(1,0,2);ab=b-a;ac=c-a;cr=np.cross(ab,ac);ar=N(cr)/AR;return v,u,ln,er,ab,ac,cr,ar
 def fn(d):
  _,_,_,er,_,_,_,ar=calc(d);return np.r_[np.minimum(er-.502,0)+np.maximum(er-1.998,0),np.minimum(ar-.502,0)+np.maximum(ar-1.998,0),d*.0004]
 def jac(d):
  v,u,ln,er,ab,ac,cr,ar=calc(d);ge=u/np.maximum(ln[:,None],1e-24)/LL[:,None];ge*=((er<.502)|(er>1.998))[:,None];n=cr/np.maximum(N(cr)[:,None],1e-24);gb=np.cross(ac,n)/AR[:,None];gc=np.cross(n,ab)/AR[:,None];ga=-gb-gc;ms=((ar<.502)|(ar>1.998))[:,None];rs=[];cs=[];vs=[]
  def app(ids,g,off):
   ok=mv[ids]>=0
   for j in range(3):rs.extend((off+np.flatnonzero(ok)).tolist());cs.extend((mv[ids[ok]]*3+j).tolist());vs.extend(g[ok,j].tolist())
  app(ee[:,0],-ge,0);app(ee[:,1],ge,0)
  for j,g in enumerate([ga*ms,gb*ms,gc*ms]):app(ff[:,j],g,len(ee))
  off=len(ee)+len(ff);rs.extend(range(off,off+nd));cs.extend(range(nd));vs.extend([.0004]*nd)
  return csr_matrix((vs,(rs,cs)),shape=(off+nd,nd))
 opt=least_squares(fn,np.zeros(nd),jac=jac,bounds=(-.35,.35),max_nfev=160,ftol=1e-10,gtol=1e-10,xtol=1e-10);v=B.copy();v[ix]=((Y[ix]+opt.x.reshape(-1,3))*S).astype('<f4');assert np.array_equal(v[C!=0],B[C!=0]);e,a,vol=metric(v);o=D/f'serratus-native-repaired-{ang}0700.npz';np.savez_compressed(o,positionsF32=v,classes=C,faces=F.astype('<u4'),restF32=q['restF32']);row={'angle':ang,'sourceCandidateSHA':H(p.read_bytes()),'candidateSHA':H(o.read_bytes()),'support':len(ix),'edgeBad':int(bad(e).sum()),'faceBad':int(bad(a).sum()),'volume':vol,'maxMoveMm':float(N((v.astype(float)-B.astype(float))/S).max()),'file':o.name};rows.append(row);print(row,flush=True)
(D/'serratus-native-localrepair0700.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
