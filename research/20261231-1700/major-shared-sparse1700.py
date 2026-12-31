"""Shared major/middle ambient map, with only source-support tetra nodes,
original virtual/raw owner constraints and the H2 box frozen. Unlike
the all-old-node extension, adjust unused old ambient nodes while
keeping every original middle source point unchanged. The later exact
source reconstruction MUST byte-match final middle high/low/decoded.
Rhomboid source weight identities remain unchanged, no new anchors."""
from pathlib import Path
import numpy as np,json,hashlib,time,itertools
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import cg,LinearOperator
D=Path('../grid1400');G=Path('../grid1700');R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();tag='major-shared-sparse-a105-h4-1700'
seed='major-shared-a105-h4-1700';z=np.load(D/(seed+'.npz'));oldtag='middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630-crease1630-dense-scap1630-adaptive1630';old=np.load(D/(oldtag+'.npz'));h=4.;lo=z['lo'];n=z['n'];node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);base=z['field'];T=z['referenceRotation'];assert np.array_equal(base[z['oldChartNodes']],old['field'])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
m=np.fromfile(D/'middle-last-local-h2-1600-combined-adaptive1630-part/middle-source-mm.bin','<f8').reshape(-1,3);j,w=weights(m,old['lo'],old['n'],4)
local=np.load('../grid1500/middle-last-local-h2-1600.npz');oldNode=np.indices(tuple(old['n'])).reshape(3,-1).T*h+old['lo'];fix=np.unique(np.r_[j.ravel(),old['pinScapula'],np.flatnonzero(((oldNode>=local['lo'])&(oldNode<=local['lo']+(local['n']-1)*2)).all(1))])
fixed=z['oldChartNodes'][fix];free=np.setdiff1d(np.arange(N),fixed);assert len(fixed)==2589
k='v58RhomboidMajor';sr=json.load(open(R/'receipt.json'));rec=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==105);f=rec['files']
def rd(p,d,sha=None):
 b=p.read_bytes()
 if sha:assert H(b)==sha
 return np.frombuffer(b,d)
X=rd(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=rd(P/f'{k}-faces.bin','<u4').reshape(-1,3);par=rd(P/f'{k}-parent.bin','<u4');w=rd(R/'reference'/f['weights']['name'],'<f4',f['weights']['sha']);c=rd(R/'reference'/f['rest']['name'],'<f4',f['rest']['sha']).reshape(-1,3).astype(float)/S;q=rd(R/pose['files'][k]['name'],'<f4',pose['files'][k]['sha']).reshape(-1,3).astype(float)/S;assert not np.any((w==0)|(w==1));guide=X+q[par]-c[par]
j,w0=weights(X,lo,n,h);jc,wc=weights(c,lo,n,h)
def mat(j,w):return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr()
W=mat(j,w0);Wc=mat(jc,wc);area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)*.5;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,1e-12);mass*=1000/mass.sum()
ia,ib=tetra_edges(n);K=graph(ia,ib,N);L=W.T@diags(mass)@W+Wc.T@Wc*(200/len(c));rhs=W.T@(mass[:,None]*guide)+Wc.T@q*(200/len(c));mu=1e-4
history=[];best=None
def test(U,label):
 global best
 assert np.array_equal(U[fixed],base[fixed]);a=J(U,ia,ib,h);m=met(a);B=T.T@a;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];m.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()));d=np.linalg.norm(W@U-guide,axis=1);dc=np.linalg.norm(Wc@U-q,axis=1);m.update(guideRMSMm=float(np.sqrt(np.mean(d*d))),guideMaxMm=float(d.max()),virtualGuideRMSMm=float(np.sqrt(np.mean(dc*dc))));history.append({'label':label,**m});print(label,m['badTets'],m['monoBad'],round(m['guideRMSMm'],4),round(m['virtualGuideRMSMm'],4),flush=True)
 if not(m['badTets']or m['monoBad']):
  score=m['guideRMSMm']**2+m['virtualGuideRMSMm']**2
  if best is None or score<best[0]:best=(score,U.copy(),label,m)
 return m
test(base,'all-old-frozen-seed')
for weight in [.002,.01,.05,.2,1.,5.]:
 A=K+weight*L+diags(np.full(N,mu));Af=A[free][:,free].tocsr();M=diags(1/Af.diagonal());b=K@base+weight*rhs+mu*base;b=b[free]-A[free][:,fixed]@base[fixed];U=base.copy()
 for c0 in range(3):
  x,info=cg(Af,b[:,c0],x0=base[free,c0],M=M,rtol=1e-8,maxiter=1400);assert info==0,(weight,c0,info);U[free,c0]=x
 q0=test(U,f'sparse-guide{weight:g}')
 if q0['badTets']or q0['monoBad']:
  st=best[1].copy()
  for a0 in [.0625,.125,.25,.5,.75]:test(st+(U-st)*a0,f'sparse-guide{weight:g}-blend{a0}')
 if time.time()-ts>220:break
rec=dict(scope=__doc__,tag=tag,seed=seed,oldtag=oldtag,lo=lo.tolist(),n=n.tolist(),nodes=N,frozenActualSupport=len(fixed),frozenOriginalChartNodes=len(z['oldChartNodes']),freeNodes=len(free),frozenNodeSHA=H(fixed.astype('<u4').tobytes()),sourceWeightsSHA=f['weights']['sha'],history=history,seconds=time.time()-ts,releaseReady=False)
if best:
 path=D/(tag+'.npz');np.savez_compressed(path,lo=lo,n=n,step=h,field=best[1],referenceRotation=T,pinTrunk=fixed,pinScapula=np.empty(0,int),oldChartNodes=z['oldChartNodes']);rec.update(selected=best[2],metrics=best[3],fieldSHA=H(best[1].tobytes()),fileSHA=H(path.read_bytes()))
(G/(tag+'.json')).write_text(json.dumps(rec,indent=2));print(rec.get('selected'),flush=True)
