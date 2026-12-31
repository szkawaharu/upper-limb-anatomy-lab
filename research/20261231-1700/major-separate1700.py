"""Separate source-conforming rhomboid-major chart at measured 105°
pose. No existing exact endpoint weights (0 or 1) are present in its
stock source; keep all original weights and raw/virtual stock guide
as existing soft controls, no new attachments. Material bounds fixed."""
from pathlib import Path
import numpy as np,json,hashlib,time,itertools
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
D=Path('../grid1400');G=Path('../grid1700');R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();h=4.;tag='major-separate-a105-h4-1700'
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
k='v58RhomboidMajor';sr=json.load(open(R/'receipt.json'));rec=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==105);f=rec['files']
def rd(p,d,sha=None):
 b=p.read_bytes()
 if sha:assert H(b)==sha
 return np.frombuffer(b,d)
X=rd(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=rd(P/f'{k}-faces.bin','<u4').reshape(-1,3);par=rd(P/f'{k}-parent.bin','<u4');w=rd(R/'reference'/f['weights']['name'],'<f4',f['weights']['sha']);c=rd(R/'reference'/f['rest']['name'],'<f4',f['rest']['sha']).reshape(-1,3).astype(float)/S;q=rd(R/pose['files'][k]['name'],'<f4',pose['files'][k]['sha']).reshape(-1,3).astype(float)/S;assert not np.any((w==0)|(w==1));guide=X+q[par]-c[par]
lo=np.floor(np.r_[X,c].min(0)/h)*h-h;hi=np.ceil(np.r_[X,c].max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);j,w0=weights(X,lo,n,h);jc,wc=weights(c,lo,n,h)
def mat(j,w):return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr()
W=mat(j,w0);Wc=mat(jc,wc);area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)*.5;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,1e-12);mass*=1000/mass.sum()
a=(mass[:,None]*X).sum(0)/mass.sum();b=(mass[:,None]*guide).sum(0)/mass.sum();u,d,v=np.linalg.svd((X-a).T@(mass[:,None]*(guide-b)));T=v.T@u.T
if np.linalg.det(T)<0:v[-1]*=-1;T=v.T@u.T
assert np.linalg.det(T)>0;ref=(node-a)@T.T+b;ia,ib=tetra_edges(n);K=graph(ia,ib,N);L=W.T@diags(mass)@W+Wc.T@Wc*(200/len(c));rhs=W.T@(mass[:,None]*guide)+Wc.T@q*(200/len(c));mu=1e-5
history=[];best=None
def test(U,label):
 global best
 a=J(U,ia,ib,h);m=met(a);B=T.T@a;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];m.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()));d=np.linalg.norm(W@U-guide,axis=1);dc=np.linalg.norm(Wc@U-q,axis=1);m.update(guideRMSMm=float(np.sqrt(np.mean(d*d))),guideMaxMm=float(d.max()),virtualGuideRMSMm=float(np.sqrt(np.mean(dc*dc))));history.append({'label':label,**m});print(label,m['badTets'],m['monoBad'],round(m['guideRMSMm'],4),round(m['virtualGuideRMSMm'],4),flush=True)
 if not(m['badTets']or m['monoBad']):
  score=m['guideRMSMm']**2+m['virtualGuideRMSMm']**2
  if best is None or score<best[0]:best=(score,U.copy(),label,m)
 return m
test(ref,'rigid-fit')
for weight in [.002,.01,.05,.2,1.,3.,10.,30.]:
 A=K+weight*L+diags(np.full(N,mu));U=splu(A.tocsc()).solve(K@ref+weight*rhs+mu*ref);q0=test(U,f'guide{weight:g}')
 if best is not None and (q0['badTets']or q0['monoBad']):
  st=best[1].copy()
  for a in [.125,.25,.5,.75]:test(st+(U-st)*a,f'guide{weight:g}-blend{a}')
 if time.time()-ts>160:break
rec=dict(scope=__doc__,tag=tag,lo=lo.tolist(),n=n.tolist(),nodes=N,sourceWeightsSHA=f['weights']['sha'],originalTrueOwners=0,history=history,seconds=time.time()-ts,releaseReady=False)
if best:
 path=D/(tag+'.npz');np.savez_compressed(path,lo=lo,n=n,step=h,field=best[1],referenceRotation=T,pinTrunk=np.empty(0,int),pinScapula=np.empty(0,int));rec.update(selected=best[2],metrics=best[3],fieldSHA=H(best[1].tobytes()),fileSHA=H(path.read_bytes()))
(G/(tag+'.json')).write_text(json.dumps(rec,indent=2));print(rec.get('selected'),flush=True)
