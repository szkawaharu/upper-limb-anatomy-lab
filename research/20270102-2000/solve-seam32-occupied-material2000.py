"""Offline exact-boundary replay and all-tetra material penalty diagnostic.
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
O=Path('../grid2000');cert=O/'seam32-boundary-exact2000.json.gz';q=json.loads(gzip.decompress(cert.read_bytes()))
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
assert len(fixed)==1511 and nf==10705,(len(fixed),nf)
# No original raw data or old fields needed for this initialization. Fit a
# rigid mathematical gauge (not a bone pose) and harmonic equality correction.
T=Rotation.from_rotvec(json.load(open(O/'seam32-boundary-exact2000-all-direction-gauge.json'))['bestRotation']).as_matrix()
from pathlib import Path
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=met')])
ia,ib=tetra_edges(np.array(n));m=len(ia);occ=np.load(O/'seam32-occupied-mask.npz');active=np.tile(occ['mat'].ravel(),6);assert active.sum()==22764 and len(active)==m;K=graph(ia,ib,N)+diags(np.full(N,1e-5))
guide=(node-node[fixed].mean(0))@T.T+C[fixed].mean(0);U=splu((P.T@K@P).tocsc()).solve(P.T@(K@(guide-C)));base=C+P@U
assert np.array_equal(base[fixed],C[fixed])
eqX=np.array([[float(Q(v))for v in a]for a,b in q['eq']]);eqY=np.array([[float(Q(v))for v in b]for a,b in q['eq']]);r=[];c=[];v=[]
for i,(p,y)in enumerate(q['eq']):
 for j,w in weights([Q(x)for x in p]).items():r.append(i);c.append(j);v.append(float(w))
E=coo_matrix((v,(r,c)),shape=(len(r)and len(q['eq']),N)).tocsr()
def assess(F):
 A=J(F,ia,ib,float(h));s=np.linalg.svd(A[active],compute_uv=False);M=T.T@A;mo=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];return dict(material=met(A[active]),monoBad=int((mo<.005).sum()),monoMin=float(mo.min()),upperBad=int((s[:,0]>2).sum()),upperMax=float(s[:,0].max()),traceResidual=float(abs(E@F-eqY).max()),exactFixed=bool(np.array_equal(F[fixed],C[fixed])))
J0=J(base,ia,ib,float(h));result=dict(scope=__doc__,certificateSHA=hashlib.sha256(cert.read_bytes()).hexdigest(),exactEquationsReplayed=len(q['eq']),nodes=N,variables=nf*3,tets=m,basisNonzeros=P.nnz,initial=assess(base),history=[],releaseReady=False)
print('offline replay',result['exactEquationsReplayed'],'variables',nf*3,'initial',result['initial'],flush=True)
# All-tetra material penalty (nonconvex) with natural graph metric and
# backtracking. Every original threshold remains mandatory for acceptance.
L=splu((P.T@K@P).tocsc());aa=ia.ravel();bb=ib.ravel();hv=float(h);t0=time.time()
def objective(Z,grad=False):
 F=C+P@Z;AA=J(F,ia,ib,hv);A=AA[active];U0,s,V=np.linalg.svd(A,full_matrices=False)
 low=np.minimum(s-.505,0);high=np.maximum(s-1.995,0);gsv=low+high
 plo=np.minimum(s[:,1]*s[:,2]-.505,0);phi=np.maximum(s[:,0]*s[:,1]-1.995,0)
 gsv[:,1]+=plo*s[:,2]+phi*s[:,0];gsv[:,2]+=plo*s[:,1];gsv[:,0]+=phi*s[:,1]
 det=np.linalg.det(A);dlo=np.minimum(det-.505,0);dhi=np.maximum(det-1.995,0)
 M=T.T@AA;e,Q0=np.linalg.eigh((M+M.transpose(0,2,1))*.5);ev=np.minimum(e-.0052,0)
 loss=.5*(np.sum(low**2)+np.sum(high**2)+np.sum(plo**2)+np.sum(phi**2)+np.sum(dlo**2)+np.sum(dhi**2)+5*np.sum(ev**2))
 if not grad:return float(loss)
 cof=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2)
 g=5*T@((Q0*ev[:,None,:])@Q0.transpose(0,2,1));g[active]+=(U0*gsv[:,None,:])@V+(dlo+dhi)[:,None,None]*cof
 tg=g.transpose(0,2,1).reshape(-1,3)/hv;d=np.stack([np.bincount(bb,weights=tg[:,i],minlength=N)-np.bincount(aa,weights=tg[:,i],minlength=N)for i in range(3)],1)
 return float(loss),P.T@d
# Fresh source-based material-node guide, not previous rejected fields.
src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')])
def evalz(z,x):
 j,w=weights(x,z['lo'],z['n'],float(z['step']));return np.einsum('ij,ijk->ik',w,z['field'][j])
def nodeMask(mask):
 out=np.zeros(tuple(n),bool)
 for corner in itertools.product([0,1],repeat=3):
  out[tuple(slice(k,k+s)for k,s in zip(corner,mask.shape))]|=mask
 return out.ravel()
mD=nodeMask(occ['deltoid']);mS=nodeMask(occ['serratus']);assert not (mD&mS).any()
sourceGuide=guide.copy();sourceGuide[mD]=evalz(np.load('../grid1900/deltoid-fresh1351900.npz'),node[mD]);sourceGuide[mS]=evalz(np.load('../grid1900/serratus-fresh1351900-h12.npz'),node[mS]);W=diags((mD|mS).astype(float));options=[('fresh harmonic',U.copy())]
for lam in (.025,.1,.5,2.):
 A0=W+lam*K;Z=splu((P.T@A0@P).tocsc()).solve(P.T@(W@(sourceGuide-C)+lam*K@(guide-C)));options.append((f'fresh source occupied lambda{lam}',Z))
scores=[dict(name=name,penalty=objective(z),metrics=assess(C+P@z))for name,z in options];result['freshInitialComparisons']=scores;chosen=min(range(len(options)),key=lambda i:scores[i]['penalty']);print('initial alternatives',scores,'selected',options[chosen][0],flush=True)
X0=options[chosen][1].copy();Y0=X0.copy();t=1.;old=objective(X0);best=None;result['initialPenalty']=old;step=.1
print('initial material penalty',old,flush=True)
def line(Y0,step):
 loss,g=objective(Y0,True);p=L.solve(g);p0=float(np.sum(p*g));assert p0>=-1e-9
 for k in range(14):
  Z=Y0-step*p;new=objective(Z)
  if new<=loss-.0001*step*p0+1e-10:return Z,new,step
  step*=.5
 return Y0,loss,step
for it in range(1,401):
 Z,new,step=line(Y0,min(1.,step*1.2))
 if new>old+1e-9:
  Y0=X0.copy();t=1.;Z,new,step=line(Y0,step)
  if new>old+1e-8:break
 nt=(1+np.sqrt(1+4*t*t))/2;Y0=Z+(t-1)/nt*(Z-X0);X0=Z;t=nt;old=new
 if it%25==0 or it==1:
  z=assess(C+P@X0);rec=dict(iteration=it,penalty=new,metrics=z,seconds=time.time()-t0,step=step);print(rec,flush=True);result['history'].append(rec)
  best=rec if best is None or rec['penalty']<best['penalty']else best;result['best']=best;(O/'seam32-occupied-material2000.json').write_text(json.dumps(result,indent=2)+'\n')
  if not z['material']['badTets'] and not z['monoBad'] and z['traceResidual']<1e-8:
   # Numerical candidate only; exact rational reconstruction + source mesh,
   # contact and real render must still pass. Never save failed geometry.
   np.savez_compressed(O/'seam32-occupied-material-candidate2000.npz',field=C+P@X0,lo=list(map(float,lo)),n=n,step=float(h),referenceRotation=T,certificateSHA=result['certificateSHA']);break
  if time.time()-t0>420:break
