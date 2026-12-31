"""Separate high135 raw rhomboid major chart, no original exact 0/1
owner controls present. Preserve original source weights as soft
material guides, not new attachments. ADMM all-plane material shape
and monotonicity screening; full bone/contact/actual checks independent.
Compare weight-based guide and small amount of existing stock raw guide."""
from pathlib import Path
import numpy as np,json,hashlib,time,itertools
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=Path('../grid1400');R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';G=Path('../grid1900');G.mkdir(exist_ok=True);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=met')])
k='v58RhomboidMajor';sr=json.load(open(R/'receipt.json'));rec=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==135);f=rec['files']
def rd(path,t,sha=None):
 b=path.read_bytes()
 if sha:assert H(b)==sha
 return np.frombuffer(b,t)
X=rd(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=rd(P/f'{k}-faces.bin','<u4').reshape(-1,3);par=rd(P/f'{k}-parent.bin','<u4');w=rd(R/'reference'/f['weights']['name'],'<f4',f['weights']['sha']);c=rd(R/'reference'/f['rest']['name'],'<f4',f['rest']['sha']).reshape(-1,3).astype(float)/S;q=rd(R/pose['files'][k]['name'],'<f4',pose['files'][k]['sha']).reshape(-1,3).astype(float)/S
assert not np.any((w==0)|(w==1));guide=X+q[par]-c[par];rig=pose['meta']['bones']['scapula'];rot=Rotation.from_quat(rig['q']);rest=np.array(rig['rest'])/S;pos=np.array(rig['p'])/S
skin=lambda x,z:x+(rot.apply(x-rest)+pos-x)*z[:,None]
skinRaw=skin(X,w[par]);skinVirtual=skin(c,w)
z=np.load(D/'major-rigid0.25-a135-h8-1900.npz');lo,n,h=z['lo'],z['n'],float(z['step']);node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);T=z['referenceRotation'];j,w0=weights(X,lo,n,h);jc,wc=weights(c,lo,n,h)
def mat(j,w):return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr()
W=mat(j,w0);Wc=mat(jc,wc);area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,1e-12);mass*=1000/mass.sum()
ia,ib=tetra_edges(n);K=graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();L=W.T@diags(mass)@W+Wc.T@Wc*(200/len(c));mu=1e-5
def assess(Y):
 A=J(Y,ia,ib,h);m=met(A);B=T.T@A;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];m.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()))
 p=W@Y;pc=Wc@Y
 for label,P0,Q0 in [('skin',p,skinRaw),('stock',p,guide),('virtualSkin',pc,skinVirtual),('virtualStock',pc,q)]:m[label+'RMSMm']=float(np.sqrt(np.mean(np.sum((P0-Q0)**2,axis=1))))
 return m
def good(q):return not(q['badTets']or q['monoBad'])
def project(A):
 C=proj(A);v=T.T@C;mine=np.linalg.eigvalsh((v+v.transpose(0,2,1))*.5)[:,0];k=np.clip((.03-mine)/np.maximum(1-mine,1e-12),0,1);return C*(1-k[:,None,None])+T*k[:,None,None]
rows=[];outputs=[]
for rg in [0,.15]:
 tg=skinRaw*(1-rg)+guide*rg;vc=skinVirtual*(1-rg)+q*rg;rhs0=W.T@(mass[:,None]*tg)+Wc.T@vc*(200/len(c))
 score=lambda q:(1-rg)*(q['skinRMSMm']**2+.2*q['virtualSkinRMSMm']**2)+rg*(q['stockRMSMm']**2+.2*q['virtualStockRMSMm']**2)
 best=z['field'].copy();bestQ=assess(best);assert good(bestQ);ref=best.copy()
 for wt in [.003,.015,.08,.4,2.]:
  fac=splu((K+wt*L+diags(np.full(N,mu))).tocsc());B0=wt*rhs0+mu*ref;Y=best.copy();dual=np.zeros((len(ia),3,3))
  for i in range(1,141):
   A=J(Y,ia,ib,h);C=project(A+dual);target=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=target[:,j],minlength=N)-np.bincount(aa,weights=target[:,j],minlength=N)for j in range(3)],1)+B0;Y=fac.solve(rhs);a=J(Y,ia,ib,h);dual+=a-C
   if i%10==0 or i==1:
    m=assess(Y)
    if good(m)and score(m)<score(bestQ):best=Y.copy();bestQ=m
    elif m['badTets']<len(ia)*.05:
     for a0 in [.1,.25,.5,.75]:
      U=best+a0*(Y-best);p=assess(U)
      if good(p)and score(p)<score(bestQ):best=U;bestQ=p
    rows.append(dict(stockMix=rg,weight=wt,iteration=i,raw=m,best=bestQ))
   if i%70==0:print(rg,wt,i,m['badTets'],m['monoBad'],bestQ['skinRMSMm'],bestQ['stockRMSMm'],flush=True)
  if time.time()-ts>450:break
 label=f'major-high-a135-h8-admm-stock{rg:g}-1900';np.savez_compressed(D/(label+'.npz'),lo=lo,n=n,step=h,field=best,referenceRotation=T,pinTrunk=np.empty(0,int),pinScapula=np.empty(0,int));outputs.append(dict(tag=label,fieldSHA=H(best.tobytes()),metrics=bestQ))
(G/'major-high-admm1900.json').write_text(json.dumps(dict(scope=__doc__,weightsSHA=f['weights']['sha'],rows=rows,outputs=outputs,releaseReady=False),separators=(',',':')));print(outputs,flush=True)
