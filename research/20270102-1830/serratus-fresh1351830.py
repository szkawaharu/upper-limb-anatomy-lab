"""Independent raw serratus source chart, not a correction of rejected
stock pose. All original stock weight0 raw mapped vertices are preserved
by the stronger static-node identity constraint; stock has no weight1
endpoint proxy, no new scapula owner assignment. Fit stock displacement
as soft guide with unchanged material bounds and global monotonicity.
Numerical optimizer failure is not anatomical infeasibility."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,importlib.util
from types import SimpleNamespace
from scipy.sparse import coo_matrix,kron,eye,diags
from scipy.sparse.linalg import splu
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat','research/20261231-1000/component-material1000.py');g=mat.g
D=Path('../grid1830/serratus');O=Path('../grid1830');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(D/'receipt.json'));assert r['sourceExact']and r['sourceTopologyOK']
def rd(k,dtype,shape):
 q=r['files'][k];b=(D/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,dtype).reshape(shape)
S=g.S;X0=rd('sourceWorld','<f8',(-1,3));X=X0/S;F=rd('faces','<u4',(-1,3)).astype(int);proxy=rd('proxyStatic','u1',(-1,)).astype(bool);guide=rd('guideWorld','<f8',(-1,3))/S;assert np.max(np.abs(X[proxy]-guide[proxy]),initial=0)<1e-10;guide[proxy]=X[proxy]
h=float(sys.argv[1]);itmax=int(sys.argv[2]);coarseIters=int(sys.argv[3]);label=f'serratus-fresh1351830-h{h:g}';ts=time.time()
lo=np.floor(X.min(0)/h)*h-h;hi=np.ceil(X.max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);j,w=g.weights(X,lo,n,h);fixed=np.unique(j[proxy].ravel());free=np.setdiff1d(np.arange(N),fixed);assert len(free)>0
occ,boundary,proof=mat.o.occupancy(X0,F,lo,n,h);ia0,ib0=g.tetra_edges(n);active=np.tile(occ.ravel(),6);surf=np.tile(boundary.ravel(),6)[active];ia,ib=ia0[active],ib0[active]
area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;assert np.min(area)>0;aw=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));aw/=aw.mean()
A=coo_matrix((w.ravel(),(np.repeat(np.arange(len(X)),4),j.ravel())),shape=(len(X),N)).tocsr();K=g.graph(ia0,ib0,N);lam=.06;d0=guide-X
# Smooth unconstrained LS guide proposal (only initialization, no acceptance).
L=A.T@diags(aw)@A+lam*K+diags(np.full(N,1e-7));rhs=A.T@(aw[:,None]*d0);dd=np.zeros((N,3));dd[free]=splu(L[free][:,free].tocsc()).solve(rhs[free])
class Chart:
 def __init__(self):self.ia=ia;self.ib=ib;self.surf=surf;self.V=np.zeros((0,0));self.support=np.empty(0,int);self.N=N;self.h=h;self.lo=lo;self.n=n
 def project(self,Y):z=Y.copy();z[fixed]=node[fixed];return z
ch=Chart();m=SimpleNamespace(g=g,h=h,charts={0:ch},offset=np.array([0,N]),flatten=lambda Y:Y[0].ravel())
def met(Y):
 J=g.J(Y,ia0,ib0,h);s=np.linalg.eigvalsh(.5*(J+J.transpose(0,2,1)))[:,0];r=mat.metrics(J[active],surf);e=A@(Y-node)-d0;loss=float(np.sum(aw[:,None]*e*e)+lam*np.sum((Y-node)*(K@(Y-node))));r.update(monoMin=float(s.min()),monoBad=int((s<.012).sum()),guideRMSmm=float(np.sqrt(np.sum(aw[:,None]*e*e)/aw.sum())),freeGuideRMSmm=float(np.sqrt(np.sum(aw[~proxy,None]*e[~proxy]**2)/aw[~proxy].sum())),maxProxyErrorMm=float(np.max(np.abs((A@(Y-node))[proxy]),initial=0)),loss=loss);return r
def good(r):return r['badTets']==0 and r['monoBad']==0 and r['maxProxyErrorMm']<1e-10
def extra(Y,trust,inequality,off):
 J=g.J(Y[0],ia0,ib0,h);e,V=np.linalg.eigh(.5*(J+J.transpose(0,2,1)));n0=0
 for i,k in zip(*np.where(e<.04+6*trust/h)):
  v=V[i,:,k];grad=-np.outer(v,v).T/h;aa=3*ia0[i,:,None]+np.arange(3);bb=3*ib0[i,:,None]+np.arange(3)
  inequality(np.r_[aa.ravel(),bb.ravel()],np.r_[-grad.ravel(),grad.ravel()],float(e[i,k]-.014));n0+=1
 return {'ambientMonoRows':n0}
m.extraInequalities=extra
# coarse control basis retains smooth fine update, with frozen fine nodes
# imposed as exact update equations. Fine fallback constrains their bounds.
nc=np.ceil((n-1)/2).astype(int)+1;jj,ww=g.weights(node,lo,nc,2*h);B=kron(coo_matrix((ww.ravel(),(np.repeat(np.arange(N),4),jj.ravel())),shape=(N,int(np.prod(nc)))).tocsr(),eye(3),format='csr');m.coarseBasis=B;m.fixedNodes=fixed
tm=load('tm','research/20261231-1030/tangent-step1030.py');s=Path('research/20261231-1030/tangent-step1030.py').read_text()
s=s.replace(' A=coo_matrix((vu,(ru,cu))',' extra=m.extraInequalities(Y,trust,inequality,off)\n if m.useCoarse:\n  for i in m.fixedNodes:\n   for k in range(3):equality([3*i+k],[1.])\n A=coo_matrix((vu,(ru,cu))')
s=s.replace(' c=m.flatten(G);',' B=m.coarseBasis if m.useCoarse else None\n if B is not None:A=A@B;E=E@B\n c=(B.T@m.flatten(G)) if B is not None else m.flatten(G);')
s=s.replace("r=linprog(c,A_ub=A,b_ub=np.array(rhs),A_eq=E,b_eq=np.array(eq),bounds=(-trust,trust)","bounds=(-trust,trust) if m.useCoarse else [((0.,0.) if (i//3 in m.fixedSet) else (-trust,trust))for i in range(N)]\n r=linprog(c,A_ub=A,b_ub=np.array(rhs),A_eq=E,b_eq=np.array(eq),bounds=bounds")
s=s.replace("'variables':N","'variables':len(c),'fineVariables':N,'monoGuard':extra")
s=s.replace('return d,meta','return np.asarray(B@d) if B is not None else d,meta')
assert 'm.fixedNodes' in s and 'B.T@m.flatten(G)' in s and 'bounds=bounds' in s
exec(compile(s,'serratus-tangent','exec'),tm.__dict__);m.fixedSet=set(map(int,fixed))
Y=node.copy();base=met(Y);assert good(base);a=1.
while a>1e-6:
 z=ch.project(node+a*dd);q=met(z)
 if good(q):Y=z;break
 a*=.5
history=[{'iteration':0,'unconstrainedStepFraction':a,**met(Y)}];print('init',label,'nodes',N,'static lock',len(fixed),'free',len(free), 'active',len(ia),'guide',base['guideRMSmm'],'seed',history[-1],flush=True)
trust=1.5
for it in range(1,itmax+1):
 m.useCoarse=it<=coarseIters;old=met(Y);d=Y-node;e=A@d-d0;G=2*(A.T@(aw[:,None]*e)+lam*K@d);G[fixed]=0
 if it==coarseIters+1:trust=.8
 delta,lp=tm.lp_direction(m,{0:Y},{0:G},{},trust=trust,interior=.001)
 if delta is None:
  history.append({'iteration':it,'LP':lp,'alpha':0,**old});trust*=.5
  if trust<.02:break
  continue
 alpha=1.;ok=False
 for _ in range(12):
  z=ch.project(Y+alpha*delta.reshape(N,3));q=met(z)
  if good(q)and q['loss']<old['loss']-1e-7:ok=True;break
  alpha*=.5
 if ok:Y=z;trust=max(.025,min(2.5 if m.useCoarse else 1.,trust*max(.4,min(1.25,2*alpha))))
 else:alpha=0;trust*=.5;q=old
 history.append({'iteration':it,'LP':lp,'alpha':alpha,'coarseControl':m.useCoarse,**q});print(label,it,'coarse',m.useCoarse,'alpha',alpha,'guide',round(q['guideRMSmm'],4),'free',round(q['freeGuideRMSmm'],4),'mono',round(q['monoMin'],4),'sec',round(time.time()-ts,1),flush=True)
 if trust<.02 or time.time()-ts>380:break
end=met(Y);assert good(end);pos=(np.einsum('ij,ijk->ik',w,Y[j])*S).astype('<f4');assert np.array_equal(Y[fixed],node[fixed]) and np.isin(j[proxy],fixed).all();numericStaticRoundingMismatch=int(np.any(pos[proxy]!=X0[proxy].astype('<f4'),axis=1).sum());pos[proxy]=X0[proxy].astype('<f4');f=O/(label+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=Y,sourceIndices=np.arange(len(X)),position=pos,retained=occ,boundary=boundary,referenceRotation=np.eye(3),staticNodes=fixed)
out={'scope':__doc__,'label':label,'h':h,'nodes':N,'staticNodes':len(fixed),'freeNodes':len(free),'originalRawStaticProxyVertices':int(proxy.sum()),'staticNumericRoundedMismatchBeforeExactSourceEncoding':numericStaticRoundingMismatch,'originalStockMovingOwnerProxyAbsent':True,'occupancy':proof,'sourceReceiptSHA':H((D/'receipt.json').read_bytes()),'initial':base,'history':history,'final':end,'fieldSHA':H(Y.tobytes()),'fileSHA':H(f.read_bytes()),'positionSHA':H(pos.tobytes()),'seconds':time.time()-ts,'releaseReady':False};(O/(label+'.json')).write_text(json.dumps(out,indent=2));print(label,'DONE',end,flush=True)
