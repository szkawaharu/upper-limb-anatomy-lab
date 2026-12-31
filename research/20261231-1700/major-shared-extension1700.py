"""Extend the exact middle-trapezius H4 ambient field to original raw
rhomboid major without changing ANY existing H4 node. The rhomboid
stock weights have no exact 0/1 endpoints: preserve unchanged weights
as a soft guide, do not invent or reassign anatomical anchors. H2
local patch does not overlap rhomboid. Compare material/monotonic
bounds and guide fit, then independent shape, bone and contacts."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,itertools
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.optimize import minimize
D=Path('../grid1400');G=Path('../grid1700');P=D/'neighbor-raw1430';R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
seed='middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630-crease1630-dense-scap1630-adaptive1630';z=np.load(D/(seed+'.npz'));assert H(z['field'].tobytes())=='b789c4bc25ce72bd725cccf675c8040089781f1c18cfd4bc2121d4d48367e4ef';h=4.;tag='major-shared-a105-h4-1700'
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
k='v58RhomboidMajor';sr=json.load(open(R/'receipt.json'));rec=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==105);f=rec['files']
def rd(p,d,sha=None):
 b=p.read_bytes()
 if sha:assert H(b)==sha
 return np.frombuffer(b,d)
X=rd(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=rd(P/f'{k}-faces.bin','<u4').reshape(-1,3);par=rd(P/f'{k}-parent.bin','<u4');w=rd(R/'reference'/f['weights']['name'],'<f4',f['weights']['sha']);c=rd(R/'reference'/f['rest']['name'],'<f4',f['rest']['sha']).reshape(-1,3).astype(float)/S;q=rd(R/pose['files'][k]['name'],'<f4',pose['files'][k]['sha']).reshape(-1,3).astype(float)/S
assert not np.any((w==0)|(w==1)) and len(par)==len(X);guide=X+q[par]-c[par]
L2=np.load('../grid1500/middle-last-local-h2-1600.npz');assert X[:,0].max()<L2['lo'][0]
oldLo=z['lo'];oldN=z['n'];oldHi=oldLo+(oldN-1)*h;oldNode=np.indices(tuple(oldN)).reshape(3,-1).T*h+oldLo
# Extend only as necessary; no old lattice shifts. Coarse virtual guide
# vertices included so no original binding controls are discarded.
lo=np.minimum(oldLo,np.floor(np.r_[X,c].min(0)/h)*h-h);hi=np.maximum(oldHi,np.ceil(np.r_[X,c].max(0)/h)*h+h);n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node)
fixed=np.ravel_multi_index(np.rint((oldNode-lo)/h).astype(int).T,tuple(n));assert np.array_equal(node[fixed],oldNode);free=np.setdiff1d(np.arange(N),fixed);T=z['referenceRotation'];j,w0=weights(X,lo,n,h)
jc,wc=weights(c,lo,n,h)
def mat(j,w):return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr()
W=mat(j,w0);Wc=mat(jc,wc);area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)*.5;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,1e-12);mass*=1000/mass.sum()
ia,ib=tetra_edges(n);K=graph(ia,ib,N);L=W.T@diags(mass)@W+Wc.T@Wc*(200/len(c));rhs=W.T@(mass[:,None]*guide)+Wc.T@q*(200/len(c));mu=1e-5
def assess(U):
 assert np.array_equal(U[fixed],z['field']);a=J(U,ia,ib,h);m=met(a);B=T.T@a;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];m.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()));d=np.linalg.norm(W@U-guide,axis=1);dc=np.linalg.norm(Wc@U-q,axis=1);m.update(guideRMSMm=float(np.sqrt(np.mean(d*d))),guideMaxMm=float(d.max()),virtualGuideRMSMm=float(np.sqrt(np.mean(dc*dc))));return m
history=[];best=None
def test(U,label):
 global best
 q=assess(U);history.append({'label':label,**q});print(label,q['badTets'],q['monoBad'],round(q['guideRMSMm'],3),round(q['virtualGuideRMSMm'],3),flush=True)
 if not(q['badTets']or q['monoBad']):
  score=q['guideRMSMm']**2+q['virtualGuideRMSMm']**2
  if best is None or score<best[0]:best=(score,U.copy(),label,q)
 return q
assert np.all(lo[[0,2]]==oldLo[[0,2]])and np.all(hi==oldHi)and lo[1]<oldLo[1],(lo,hi,oldLo,oldHi)
clipped=node.copy();clipped[:,1]=np.maximum(clipped[:,1],oldLo[1]);ii=np.ravel_multi_index(np.rint((clipped-oldLo)/h).astype(int).T,tuple(oldN));base=z['field'][ii];dy=node[:,1]-clipped[:,1]
oldCube=z['field'].reshape(tuple(oldN)+(3,));d=(oldCube[:,1]-oldCube[:,0])/h;meanDirection=d.mean((0,1));print('grid',lo,hi,n,'new nodes',len(free),'boundary direction',meanDirection,flush=True)
for name,direction in [('identity-y',np.array([0.,1.,0.])),('reference-y',T[:,1]),('mean-first-column',meanDirection)]:
 U=base+dy[:,None]*direction;U[fixed]=z['field'];test(U,name)
# Solve guide-conditioned extension with original chart as hard Dirichlet condition.
for weight in [.002,.01,.05,.2,1.]:
 A=K+weight*L+diags(np.full(N,mu));Q=base+dy[:,None]*T[:,1];Q[fixed]=z['field']
 b=K@node+weight*rhs+mu*node;Q[free]=splu(A[free][:,free].tocsc()).solve(b[free]-A[free][:,fixed]@Q[fixed]);q0=test(Q,f'guide{weight:g}')
 if best is not None and (q0['badTets']or q0['monoBad']):
  st=best[1].copy()
  for a in [.125,.25,.5,.75]:test(st+(Q-st)*a,f'guide{weight:g}-blend{a}')
 if time.time()-ts>210:break
rec=dict(scope=__doc__,seed=seed,seedSHA=H(z['field'].tobytes()),tag=tag,lo=lo.tolist(),n=n.tolist(),nodes=N,oldNodes=len(fixed),newNodes=len(free),rawOwnerFixed=0,virtualOwnerFixed=0,weightSHA=f['weights']['sha'],history=history,seconds=time.time()-ts,releaseReady=False)
if best is not None:
 path=D/(tag+'.npz');np.savez_compressed(path,lo=lo,n=n,step=h,field=best[1],referenceRotation=T,oldChartNodes=fixed);rec.update(selected=best[2],metrics=best[3],fieldSHA=H(best[1].tobytes()),fileSHA=H(path.read_bytes()))
(G/(tag+'.json')).write_text(json.dumps(rec,indent=2));print(rec.get('selected'),flush=True)
