"""Offline exact-boundary replay and all-tetra convex penalty diagnostic.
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
# Convex necessary-condition penalty with ALL tets in each gradient. Natural
# metric is P^T K P, avoiding local spikes from sparse unconstrained cuts.
L=splu((P.T@K@P).tocsc());aa=ia.ravel();bb=ib.ravel();hv=float(h);t0=time.time()
def objective(Z,grad=False):
 F=C+P@Z;A=J(F,ia,ib,hv)
 U0,s,V=np.linalg.svd(A,full_matrices=grad);sv=np.maximum(s-2.,0)
 M=T.T@A;e,Q0=np.linalg.eigh((M+M.transpose(0,2,1))*.5);ev=np.minimum(e-.005,0)
 loss=.5*(np.sum(sv**2)+np.sum(ev**2))
 if not grad:return float(loss)
 g=(U0*sv[:,None,:])@V+T@((Q0*ev[:,None,:])@Q0.transpose(0,2,1))
 tg=g.transpose(0,2,1).reshape(-1,3)/hv
 d=np.stack([np.bincount(bb,weights=tg[:,i],minlength=N)-np.bincount(aa,weights=tg[:,i],minlength=N)for i in range(3)],1)
 return float(loss),P.T@d
# Standard preconditioned accelerated gradient on convex necessary penalty;
# Lipschitz constant <= 2/h² in graph metric. Restart on increased loss.
X0=U.copy();Y0=X0.copy();t=1.;old=objective(X0);best=None;result['initialPenalty']=old
print('initial penalty',old,flush=True)
for it in range(1,226):
 loss,g=objective(Y0,True);p=L.solve(g);Z=Y0-(hv*hv/2)*p;new=objective(Z)
 if new>old+1e-10:
  Y0=X0.copy();t=1.;loss,g=objective(Y0,True);p=L.solve(g);Z=Y0-(hv*hv/2)*p;new=objective(Z)
  assert new<=old+1e-7,(it,new,old)
 nt=(1+np.sqrt(1+4*t*t))/2;Y0=Z+(t-1)/nt*(Z-X0);X0=Z;t=nt;old=new
 if it%25==0 or it==1:
  z=assess(C+P@X0);rec=dict(iteration=it,penalty=new,metrics=z,seconds=time.time()-t0);print(rec,flush=True);result['history'].append(rec)
  best=rec if best is None or rec['penalty']<best['penalty']else best;result['best']=best;(O/'dual-penalty2000.json').write_text(json.dumps(result,indent=2)+'\n')
  if (not z['upperBad']and not z['monoBad'])or time.time()-t0>500:break
# Independent finite convex obstruction screen, no relaxed geometry saved.
# Necessary coordinate bounds derive from actual forced source anchors:
# global 2-Lipschitz implies each coordinate in all anchor-centered boxes.
dist=np.linalg.norm(node[np.array(free)][:,None]-node[fixed][None,:],axis=2)
loB=np.max(C[fixed][None,:,:]-2*dist[:,:,None],axis=1);hiB=np.min(C[fixed][None,:,:]+2*dist[:,:,None],axis=1)
assert np.all(loB<=hiB+1e-8);loB-=1e-8;hiB+=1e-8
z0=X0.copy();base0=C+P@z0;J0=J(base0,ia,ib,hv)
def rows(tids,u,v,limit):
 ids=np.r_[ib[tids].ravel(),ia[tids].ravel()];rr=np.tile(np.repeat(np.arange(len(tids)),3),2);data=np.r_[v.ravel(),-v.ravel()]/hv
 W=(coo_matrix((data,(rr,ids)),shape=(len(tids),N)).tocsr()@P).tocoo();G=coo_matrix(((W.data[:,None]*u[W.row]).ravel(),(np.repeat(W.row,3),(W.col[:,None]*3+np.arange(3)).ravel())),shape=(len(tids),3*nf)).tocsr()
 return G,limit-np.einsum('ni,nij,nj->n',u,J0[tids],v)
def cuts(A,near=False,maxNum=1800):
 U0,s,V=np.linalg.svd(A,full_matrices=False);M=T.T@A;e,Q0=np.linalg.eigh((M+M.transpose(0,2,1))*.5)
 ii,jj=np.where(s>(1.97 if near else 2.00000001));kk,ll=np.where(e<(.035 if near else .00499999))
 if len(ii)>maxNum:sel=np.argpartition(s[ii,jj],-maxNum)[-maxNum:];ii=ii[sel];jj=jj[sel]
 if len(kk)>maxNum:sel=np.argpartition(e[kk,ll],maxNum-1)[:maxNum];kk=kk[sel];ll=ll[sel]
 g=[];b=[];desc=[]
 if len(ii):
  u=U0[ii,:,jj];v=V[ii,jj,:];a,c=rows(ii,u,v,2.+1e-10);g.append(a);b.append(c);desc.extend(dict(kind='upper',tet=int(i),u=u0.tolist(),v=v0.tolist())for i,u0,v0 in zip(ii,u,v))
 if len(kk):
  v=Q0[kk,:,ll];u=-v@T.T;a,c=rows(kk,u,v,-.005+1e-10);g.append(a);b.append(c);desc.extend(dict(kind='mono',tet=int(i),v=v0.tolist())for i,v0 in zip(kk,v))
 return g,b,desc
Gset=[];Bset=[];desc=[];F=base0.copy();hist=[];time0=time.time()
for it in range(1,9):
 g,b,dd=cuts(J(F,ia,ib,hv),near=it==1,maxNum=6000 if it==1 else 1800);Gset+=g;Bset+=b;desc+=dd
 if not g:break
 G=vstack(Gset,format='csr');B0=np.concatenate(Bset);active=np.unique(G.indices);Ga=G[:,active]
 # diagnostic necessary LP with only finite directions and bounded true free nodes.
 D0=hstack([Ga,csr_matrix(-np.ones((len(B0),1)))],format='csr');bounds=list(zip((loB-z0).ravel()[active],(hiB-z0).ravel()[active]))+[(0,None)]
 sol=linprog(np.r_[np.zeros(len(active)),1.],A_ub=D0,b_ub=B0,bounds=bounds,method='highs',options={'time_limit':45.})
 r=dict(iteration=it,cuts=len(B0),activeVariables=len(active),lpStatus=int(sol.status),message=sol.message,seconds=time.time()-time0)
 if sol.x is not None:
  d=np.zeros(3*nf);d[active]=sol.x[:-1];F=C+P@(z0+d.reshape(nf,3));r.update(slack=float(sol.x[-1]),metrics=assess(F))
 print('FINITE LP',r,flush=True);hist.append(r)
 ans=dict(scope='finite necessary-direction LP; positive slack is only a numerical obstruction until rational dual verification',certificateSHA=result['certificateSHA'],history=hist,releaseReady=False)
 (O/'finite-direction-obstruction2000.json').write_text(json.dumps(ans,indent=2)+'\n')
 if not sol.success or (sol.x is not None and sol.x[-1]>1e-6)or time.time()-time0>240:
  if sol.success and sol.x[-1]>1e-6:
   # Store only dual direction witness; exact arithmetic replay required.
   lam=-sol.ineqlin.marginals;used=np.flatnonzero(lam>1e-9)
   witness=dict(scope='numerical positive slack witness; not exact proof',referenceRotation=Rotation.from_matrix(T).as_rotvec().tolist(),rows=[dict(desc[i],weight=float(lam[i]))for i in used],slack=float(sol.x[-1]),releaseReady=False)
   (O/'finite-direction-dual2000.json').write_text(json.dumps(witness,indent=2)+'\n')
  break
