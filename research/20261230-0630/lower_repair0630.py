"""Absolute 85–87 trapezius lower extension. Start from fixed 87
candidate correction transported unchanged in world; solve local
edge/face ratio residuals backwards while maintaining exact 87,
same anatomical pins and original 85–87 source. Sampled only."""
import numpy as np,json,hashlib
from pathlib import Path as P
from scipy.optimize import least_squares
from scipy.sparse import csr_matrix
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
D=P('results');raw=P('replay/recovery1226-1830/work/next90/1830-p90-trap-80-90-smallface.npz');p=np.load(raw);X=p['rest'];F=p['sourceFaces'];C=p['classes'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];qpath=D/'lower-world-constant0630.npz';q=np.load(qpath);angles=q['angles'];ks=np.searchsorted(A,angles);assert np.array_equal(A[ks],angles);base=B[ks].copy();base[:,q['index']]=q['position'];G=base[-1].copy();assert H(G.tobytes())==json.load(open('/tmp/final-guard0600/corrected-manifest.json'))['rows'][0]['sha']
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);t=X[F]-ctr;V0=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6
def metric(v):
 v=v.astype(float)/S;er=N(v[E[:,1]]-v[E[:,0]])/L;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/AA;t=v[F]-ctr;vol=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6/V0;return er,ar,float(vol)
bad=lambda a:(a<.5)|(a>2)
trial=json.load(open(D/'lower-trials0630.json'))['trials'][0];assert trial['name']=='world-constant'
seed=set()
for r in trial['rows']:seed.update(E[r['badEdge']].ravel());seed.update(F[r['badFace']].ravel())
for k in range(2):seed.update(E[np.isin(E,list(seed)).any(1)].ravel())
ix=np.array(sorted(i for i in seed if C[i]==0));mv=np.full(len(X),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi];LL=L[ei];AR=AA[fi];nd=len(ix)*3
print('support',len(ix),'edges',len(ee),'faces',len(ff),flush=True)
prev=np.zeros(nd);V=base.copy();rows=[];limits=np.array([.502,1.998]);O=D/'lower-repair0630.json'
for k in range(len(angles)-1,-1,-1):
 y=base[k].astype(float)/S
 def calc(d):
  v=y.copy();v[ix]+=d.reshape(-1,3);w=v[ee[:,1]]-v[ee[:,0]];ln=N(w);er=ln/LL;aa,bb,cc=v[ff].transpose(1,0,2);ab=bb-aa;ac=cc-aa;cr=np.cross(ab,ac);ar=N(cr)/AR;return v,w,ln,er,ab,ac,cr,ar
 def fn(d):
  _,_,_,er,_,_,_,ar=calc(d);return np.r_[np.minimum(er-.502,0)+np.maximum(er-1.998,0),np.minimum(ar-.502,0)+np.maximum(ar-1.998,0),d*.0003,(d-prev)*.00025]
 def jac(d):
  v,w,ln,er,ab,ac,cr,ar=calc(d);ge=w/np.maximum(ln[:,None],1e-24)/LL[:,None];ge*=((er<.502)|(er>1.998))[:,None];n=cr/np.maximum(N(cr)[:,None],1e-24);gb=np.cross(ac,n)/AR[:,None];gc=np.cross(n,ab)/AR[:,None];ga=-gb-gc;ms=((ar<.502)|(ar>1.998))[:,None];rs=[];cs=[];vs=[]
  def app(ids,g,off):
   ok=mv[ids]>=0
   for j in range(3):rs.extend((off+np.flatnonzero(ok)).tolist());cs.extend((mv[ids[ok]]*3+j).tolist());vs.extend(g[ok,j].tolist())
  app(ee[:,0],-ge,0);app(ee[:,1],ge,0)
  for j,g in enumerate([ga*ms,gb*ms,gc*ms]):app(ff[:,j],g,len(ee))
  off=len(ee)+len(ff);rs.extend(range(off,off+2*nd));cs.extend(list(range(nd))*2);vs.extend([.0003]*nd+[.00025]*nd)
  return csr_matrix((vs,(rs,cs)),shape=(off+2*nd,nd))
 if k==len(angles)-1:d=np.zeros(nd)
 else:
  ini=prev if np.linalg.norm(fn(prev))<np.linalg.norm(fn(np.zeros(nd)))else np.zeros(nd)
  opt=least_squares(fn,np.clip(ini,-.35,.35),jac=jac,bounds=(-.35,.35),max_nfev=90,ftol=1e-9,gtol=1e-9,xtol=1e-9);d=opt.x
 v=base[k].copy();v[ix]=((y[ix]+d.reshape(-1,3))*S).astype('<f4');assert np.array_equal(v[C!=0],base[k,C!=0]);er,ar,vol=metric(v);r={'angle':float(angles[k]),'badEdges':np.flatnonzero(bad(er)).tolist(),'badFaces':np.flatnonzero(bad(ar)).tolist(),'volume':vol,'maxRepairMm':float(N(d.reshape(-1,3)).max()),'maxRepairStepMm':float(N((d-prev).reshape(-1,3)).max())};rows.append(r);V[k]=v;prev=d
 if k%8==0 or r['badEdges']or r['badFaces']:print(r,flush=True)
assert np.array_equal(V[-1],G)and np.array_equal(V[:,C!=0],base[:,C!=0]);I=np.unique(np.r_[q['index'],ix]);out=D/'lower-repair85-87-0630.npz';np.savez_compressed(out,index=I,angles=angles,position=V[:,I],sourceSHA=q['sourceSHA']);res={'scope':__doc__,'sourceSHA':str(q['sourceSHA']),'baseSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'candidateSHA':hashlib.file_digest(open(out,'rb'),'sha256').hexdigest(),'support':len(ix),'rows':rows[::-1],'summary':{'frames':len(rows),'badEdgeFrames':sum(bool(r['badEdges'])for r in rows),'badFaceFrames':sum(bool(r['badFaces'])for r in rows),'maxRepairMm':max(r['maxRepairMm']for r in rows),'maxRepairStepMm':max(r['maxRepairStepMm']for r in rows),'volume':[min(r['volume']for r in rows),max(r['volume']for r in rows)]},'releaseReady':False};O.write_text(json.dumps(res,indent=2));print(res['summary'],flush=True)
