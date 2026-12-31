"""Target the final dense clavicle witness at 0.103865 mm with exact
owner-nullspace directions and nearby free nodes; use independent
nonlinear shape/contact checks. Never relax the unchanged 0.1 mm gate."""
from pathlib import Path
s=Path('research/20261231-1630/dense-h2-correct1630.py').read_text().split("nselect=[]")[0]
s=s.replace("tag='middle-last-local-h2-1600-dense1630'","tag='middle-last-local-h2-1600-lastdense1630'").replace("L=np.load('../grid1500/middle-last-local-h2-1600.npz');","L=np.load('../grid1500/middle-last-local-h2-1600.npz');").replace("Y=L['field'].copy();base=Y.copy()","Y=np.load('../grid1500/middle-last-local-h2-1600-densenull2-1630-hybrid1600-meta.npz')['field'].copy();base=Y.copy()")
exec(compile(s,'last-dense-prep','exec'))
from fractions import Fraction as Q
from scipy.optimize import minimize, LinearConstraint
r=json.load(open(G/'dense-h2-owner-null1630.json'));ns=r['exactBasis'];support=sorted(set(int(i)for b in ns for i in b));Z=np.zeros((N0,len(ns)))
for k,b in enumerate(ns):
 for i,x in b.items():Z[int(i),k]=float(Q(x))
Z/=np.linalg.norm(Z,axis=0)
witness=np.load(G/'densenull2-h2-clavicle-densenull2-H2.npz');xp=witness['sourceMm'][0];t=int(np.argmin(np.linalg.norm(Pts-xp,axis=1)));assert np.linalg.norm(Pts[t]-xp)<1e-10
response=np.einsum('i,ij->j',ww[t],Z[jj[t]]);ix=np.flatnonzero(np.abs(response)>1e-10);assert len(ix)>0;print('target null response',response.tolist(),flush=True)
# Include all exact null directions touching target, plus local free lattice
# neighbors to relax material edges. Other nodes and owners remain fixed.
support0=np.flatnonzero(np.any(np.abs(Z[:,ix])>1e-12,axis=1));near=np.argsort(np.linalg.norm(node-xp,axis=1));free=[i for i in near if i not in set(L['fixed'])][:22];M0=np.c_[Z[:,ix],np.eye(N0)[:,free]];active=np.flatnonzero(np.any(M0!=0,axis=1));touch=np.isin(ia,active).any(1)|np.isin(ib,active).any(1);AA=ia[touch];AI=ib[touch];A=np.einsum('ij,ijk->ik',ww,M0[jj]);print('var basis',M0.shape[1],'active tets',len(AA),flush=True)
def field(x):return base+M0@x.reshape(-1,3)
def margin(x):
 U=field(x);V=J(U,AA,AI,h);sv=np.linalg.svd(V,compute_uv=False);de=np.linalg.det(V);q=T.T@V;mono=np.linalg.eigvalsh((q+q.transpose(0,2,1))*.5)[:,0];return np.r_[sv[:,2]-.5,2-sv[:,0],de-.5,2-de,sv[:,1]*sv[:,2]-.5,2-sv[:,1]*sv[:,0],mono-.012]-1e-8
b0=BB[0];bi=int(np.flatnonzero(b0.ids==t)[0]);assert b0.init[bi]>.1
def target(x):
 U=field(x);p=A[t]@x.reshape(-1,3)+p0[t];d=b0.query(b0.back(p[None]))[0][0];return float(np.maximum(-d,0)-b0.reserve[bi])
rows=[];rhs=[]
for b in BB:
 Q0=b.back(p0[b.ids]);d,f,bc,fl=b.query(Q0);dep=np.maximum(-d,0)-b.reserve;near=np.einsum('ij,ijk->ik',bc,b.V[b.F[f]]);v=Q0-near;nr=np.linalg.norm(v,axis=1);dr=b.rot.apply(v/np.maximum(nr[:,None],1e-15)*np.sign(d[:,None]));mask=(dep>=-.08)&(d<0)&(fl==0)&np.any(np.abs(A[b.ids])>1e-12,axis=1)
 for i in np.flatnonzero(mask):
  if b.id=='clavicle'and b.ids[i]==t:continue
  rows.append((-A[b.ids[i],:,None]*dr[i]).ravel());rhs.append(max(0.,.1-dep[i]-.00002))
lin=LinearConstraint(np.array(rows),-np.inf,np.array(rhs));print('linear guard rows',len(rows),'start target',target(np.zeros(M0.shape[1]*3)),flush=True)
sol=minimize(lambda x:float(x@x),np.zeros(M0.shape[1]*3),jac=lambda x:2*x,method='SLSQP',bounds=[(-.12,.12)]*(M0.shape[1]*3),constraints=[lin,{'type':'ineq','fun':margin},{'type':'ineq','fun':lambda x:.0995-target(x)}],options={'maxiter':30,'ftol':1e-10})
U=field(sol.x);Pnew=pos(U);rows=[b.metric(Pnew)for b in BB];mat=met(J(U,ia,ib,h));mono=np.linalg.eigvalsh((T.T@J(U,ia,ib,h)+(T.T@J(U,ia,ib,h)).transpose(0,2,1))*.5)[:,0];print(sol.success,sol.message,'target',target(sol.x),'rows',rows,'mat',mat,'mono',mono.min(),flush=True)
rec={'scope':'Targeted last dense H2 point: constrained numerical only.','seed':'middle-last-local-h2-1600-densenull2-1630','solverSuccess':bool(sol.success),'solverMessage':str(sol.message),'targetBeforeMm':float(b0.init[bi]),'targetAfterMm':target(sol.x),'rows':rows,'material':mat,'monoMin':float(mono.min()),'maxNodeDeltaMm':float(np.linalg.norm(U-base,axis=1).max()),'releaseReady':False};(Path('../grid1500')/(tag+'.json')).write_text(json.dumps(rec,indent=2))
if target(sol.x)<=.1 and not(mat['badTets']or np.any(mono<.012)or sum(a['bad']for a in rows)):
 np.savez_compressed(Path('../grid1500')/(tag+'.npz'),lo=lo,n=n,step=h,field=U,referenceRotation=T,fixed=L['fixed'],free=np.flatnonzero(np.any(U!=L['base'],axis=1)),base=L['base'])
for b in BB:b.M.close()
