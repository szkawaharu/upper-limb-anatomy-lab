"""Offline exact-boundary replay and sparse convex cutting-plane diagnostic.
The source proof is still the separately restored exact trace exporter.
No full material or geometry acceptance is inferred from these necessary
upper singular and strong monotonicity constraints. No failed field saved.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np, json,gzip,hashlib,itertools,time,sys
from scipy.sparse import coo_matrix,csr_matrix,hstack,vstack,eye,diags
from scipy.sparse.linalg import splu
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
O=Path('../grid2000');cert=O/'shared-boundary-exact2000.json.gz';q=json.loads(gzip.decompress(cert.read_bytes()))
lo=tuple(Q(x)for x in q['lo']);n=tuple(q['n']);h=Q(q['h']);N=int(np.prod(n));node=np.indices(n).reshape(3,-1).T*float(h)+np.array(lo,float)
forms={int(i):({int(j):Q(v)for j,v in a},[Q(v)for v in y])for i,a,y in q['forms']}
def weights(p):
 u=[(p[k]-lo[k])/h for k in range(3)];c=[min(n[k]-2,u[k]//1)for k in range(3)];v=[u[k]-c[k]for k in range(3)]
 assert all(0<=x<=1 for x in v);o=sorted(range(3),key=lambda k:-v[k]);w=[1-v[o[0]],v[o[0]]-v[o[1]],v[o[1]]-v[o[2]],v[o[2]]]
 st=(n[1]*n[2],n[2],1);j=[sum(c[k]*st[k]for k in range(3))]
 for k in o:j.append(j[-1]+st[k])
 return {i:x for i,x in zip(j,w)if x}
# Independent symbolically exact replay of source trace equalities.
for p,y in q['eq']:
 w=weights([Q(x)for x in p]);a={};b=[Q(0)]*3
 for i,v in w.items():
  f,r=forms[i];b=[u+v*z for u,z in zip(b,r)]
  for j,x in f.items():a[j]=a.get(j,Q(0))+v*x
 assert all(x==0 for x in a.values()) and b==[Q(x)for x in y]
for i in range(N):
 if i not in forms:forms[i]=({i:Q(1)},[Q(0)]*3)
free=sorted({j for a,b in forms.values()for j in a});ix={j:i for i,j in enumerate(free)};nf=len(free)
row=[];col=[];val=[];C=np.empty((N,3));forced=[]
for i,(a,b) in forms.items():
 C[i]=[float(v)for v in b]
 if not a:forced.append(i)
 for j,v in a.items():row.append(i);col.append(ix[j]);val.append(float(v))
P=coo_matrix((val,(row,col)),shape=(N,nf)).tocsr();fixed=np.array(forced)
assert len(fixed)==952 and nf==8135,(len(fixed),nf)
# No original raw data or old fields needed for this initialization. Fit a
# rigid mathematical gauge (not a bone pose) and harmonic equality correction.
T=Rotation.from_rotvec(q['referenceRotation']).as_matrix()
from pathlib import Path
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=met')])
ia,ib=tetra_edges(np.array(n));m=len(ia);K=graph(ia,ib,N)+diags(np.full(N,1e-5))
guide=(node-node[fixed].mean(0))@T.T+C[fixed].mean(0);U=splu((P.T@K@P).tocsc()).solve(P.T@(K@(guide-C)));base=C+P@U
assert np.array_equal(base[fixed],C[fixed])
eqX=np.array([[float(Q(v))for v in a]for a,b in q['eq']]);eqY=np.array([[float(Q(v))for v in b]for a,b in q['eq']]);r=[];c=[];v=[]
for i,(p,y)in enumerate(q['eq']):
 for j,w in weights([Q(x)for x in p]).items():r.append(i);c.append(j);v.append(float(w))
E=coo_matrix((v,(r,c)),shape=(len(r)and len(q['eq']),N)).tocsr()
def assess(F):
 A=J(F,ia,ib,float(h));s=np.linalg.svd(A,compute_uv=False);M=T.T@A;mo=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];return dict(material=met(A),monoBad=int((mo<.005).sum()),monoMin=float(mo.min()),upperBad=int((s[:,0]>2).sum()),upperMax=float(s[:,0].max()),traceResidual=float(abs(E@F-eqY).max()),exactFixed=bool(np.array_equal(F[fixed],C[fixed])))
J0=J(base,ia,ib,float(h));result=dict(scope=__doc__,certificateSHA=hashlib.sha256(cert.read_bytes()).hexdigest(),exactEquationsReplayed=len(q['eq']),nodes=N,variables=nf*3,tets=m,basisNonzeros=P.nnz,initial=assess(base),history=[],releaseReady=False)
print('offline replay',result['exactEquationsReplayed'],'variables',nf*3,'initial',result['initial'],flush=True)
# Build linear row u^T J v for chosen tets, in reduced nodal coordinates.
def rows(tids,u,v,limit):
 ids=np.r_[ib[tids].ravel(),ia[tids].ravel()];rr=np.tile(np.repeat(np.arange(len(tids)),3),2);data=np.r_[v.ravel(),-v.ravel()]/float(h)
 W=(coo_matrix((data,(rr,ids)),shape=(len(tids),N)).tocsr()@P).tocoo()
 G=coo_matrix(((W.data[:,None]*u[W.row]).ravel(),(np.repeat(W.row,3),(W.col[:,None]*3+np.arange(3)).ravel())),shape=(len(tids),3*nf)).tocsr()
 b=limit-np.einsum('ni,nij,nj->n',u,J0[tids],v)
 return G,b
def worst(A,maxrows):
 U0,s,V=np.linalg.svd(A,full_matrices=False);M=T.T@A;e,Q0=np.linalg.eigh((M+M.transpose(0,2,1))*.5)
 hi=np.flatnonzero(s[:,0]>1.999);lo0=np.flatnonzero(e[:,0]<.006)
 if len(hi)>maxrows:hi=hi[np.argpartition(s[hi,0],-maxrows)[-maxrows:]]
 if len(lo0)>maxrows:lo0=lo0[np.argpartition(e[lo0,0],maxrows-1)[:maxrows]]
 r=[];b=[]
 if len(hi):
  g,z=rows(hi,U0[hi,:,0],V[hi,0,:],1.999);r.append(g);b.append(z)
 if len(lo0):
  vv=Q0[lo0,:,0];g,z=rows(lo0,-vv@T.T,vv,-.006);r.append(g);b.append(z)
 return r,b,len(hi),len(lo0)
# Use sparse cutting planes with one shared violation slack and a tiny L1
# displacement cost. All previously learned exact linear constraints retained;
# all 46,656 tets rechecked each step, not just the selected cuts.
Gset=[];Bset=[];A=base.copy();ts=time.time();best=None
for it in range(1,13):
 g,b,k1,k2=worst(J(A,ia,ib,float(h)),600);Gset+=g;Bset+=b
 if not len(g):break
 GG=vstack(Gset,format='csr');bb=np.concatenate(Bset)
 active=np.unique(GG.indices);G=GG[:,active];nd=len(active);slack=csr_matrix(-np.ones((len(bb),1)))
 C0=hstack([G,-G,slack],format='csr');cost=np.r_[np.full(2*nd,2e-5),1.]
 # bounded diagnostic: 25mm per free coordinate relative to independent seed.
 # This is NOT global infeasibility if the solver fails or slack is positive.
 q0=linprog(cost,A_ub=C0,b_ub=bb,bounds=[(0,25.)]*(2*nd)+[(0,None)],method='highs',options={'time_limit':40.})
 rec=dict(iteration=it,addedUpper=k1,addedMono=k2,cuts=len(bb),activeVariables=nd,lpStatus=int(q0.status),lpMessage=q0.message,elapsed=round(time.time()-ts,2))
 if q0.x is not None:
  d=np.zeros(3*nf);d[active]=q0.x[:nd]-q0.x[nd:2*nd];A=C+P@(U+d.reshape(nf,3));rec.update(slack=float(q0.x[-1]),cutViolation=float(np.max(GG@d-bb)),metrics=assess(A))
  z=rec['metrics'];key=z['upperBad']+z['monoBad'];best=rec if best is None or key<best['metrics']['upperBad']+best['metrics']['monoBad'] else best
 print(rec,flush=True);result['history'].append(rec);result['best']=best;(O/'sparse-convex-boundary2000.json').write_text(json.dumps(result,indent=2)+'\n')
 if not q0.success or (rec.get('metrics')and not rec['metrics']['upperBad'] and not rec['metrics']['monoBad'])or time.time()-ts>500:break
