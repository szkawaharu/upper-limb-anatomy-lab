"""H4 local free-node plus exact nullspace adjustment. The original
owner rows remain unchanged. Affected material tets only in solve;
global material and owner and source-relative bone samples independently
checked. No release or full body contact claim."""
from pathlib import Path
s=Path('research/20261231-1530/middle-h4-nullfit1530.py').read_text();exec(compile(s[:s.index('with nd.Mesh(V,Fb) as M:')],'h4-null-local-setup','exec'))
from scipy.optimize import minimize
initial=Y.copy();z1=np.load(D/'middle-a105-h4-nullopt1530.npz');Y=z1['field'].copy();U0=Y.copy();assert owner(Y) and good(shape(Y))
adj=np.any(np.abs(B[ia])+np.abs(B[ib])>0,axis=1);A=J(Y,ia[adj],ib[adj],h);sv=np.linalg.svd(A,compute_uv=False);det=np.linalg.det(A);sl=np.min(np.c_[sv[:,2]-.5,2-sv[:,0],det-.5,2-det,sv[:,1]*sv[:,2]-.5,2-sv[:,1]*sv[:,0]],axis=1)
tight=sl<.035;nodes=np.unique(np.r_[ia[adj][tight].ravel(),ib[adj][tight].ravel()]);freeNodes=np.setdiff1d(nodes,fix);print('tight',int(tight.sum()),'freeNodes',len(freeNodes),freeNodes.tolist(),flush=True)
assert len(freeNodes)>0
# Owner row equations exactly exclude these free nodes.
assert not np.any(np.isin(oj[ow>1e-12],freeNodes))
active=adj|np.any(np.isin(ia,freeNodes)|np.isin(ib,freeNodes),axis=1);AA=ia[active];BB=ib[active]
def field(x):
 U=U0+B[:,None]*x[:3];U[freeNodes]+=x[3:].reshape(-1,3);return U
def margin(x):
 U=field(x);A=J(U,AA,BB,h);sv=np.linalg.svd(A,compute_uv=False);de=np.linalg.det(A);M=T.T@A;mono=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0]
 return np.r_[sv[:,2]-.5,2-sv[:,0],de-.5,2-de,sv[:,1]*sv[:,2]-.5,2-sv[:,1]*sv[:,0],mono-.012]-1e-7
with nd.Mesh(V,Fb) as M:
 def dep(p):
  ii=np.flatnonzero(((p>=bl)&(p<=bh)).all(1));d=np.zeros(len(p));u=np.zeros(len(p),bool)
  if len(ii):
   ds,_,_,fl,_=M.query(p[ii],threads=2);d[ii]=np.maximum(-ds,0);u[ii]=(fl!=0)&(np.abs(ds)>1e-6)
  return d,u
 reserve,u0=dep(Pts);d0,ui=dep(back(point(initial),cl));extra0=d0-reserve
 def residual(x):
  U=field(x);Q=np.einsum('ij,ijk->ik',ww[sel],U[j[sel]]);d,_=dep(back(Q,cl));return d-reserve[sel]
 N=3+3*len(freeNodes);start=np.zeros(N);sol=minimize(lambda x:float(np.dot(x,x)),start,method='SLSQP',bounds=[(-.25,.25)]*N,constraints=[{'type':'ineq','fun':margin},{'type':'ineq','fun':lambda x:.099-residual(x)}],options={'maxiter':60,'ftol':1e-10})
 x=sol.x;U=field(x);mat=shape(U);dd,u=dep(back(point(U),cl));e=dd-reserve;bad=e>.1
 r={'solverSuccess':bool(sol.success),'solverMessage':str(sol.message),'freeNodes':freeNodes.tolist(),'incidentTets':int(active.sum()),'maxNodeAdjustmentMm':float(np.linalg.norm(U-U0,axis=1).max()),'parameter':x.tolist(),'globalMaterial':mat,'ownerFloat32Exact':owner(U),'targetDepthExtraMm':e[sel].tolist(),'targetAdverse':int(bad[sel].sum()),'adverse':int(bad.sum()),'newVsOriginalWarm':int((bad&(extra0<=.1)).sum()),'unresolved':int((u0|u).sum()),'releaseReady':False}
 print(r,flush=True);(G/'middle-a105-h4-nulllocal1530.json').write_text(json.dumps(r,indent=2))
 if good(mat)and owner(U)and r['newVsOriginalWarm']==r['unresolved']==0:
  np.savez_compressed(D/'middle-a105-h4-nulllocal1530.npz',lo=lo,n=n,step=h,field=U,referenceRotation=T,pinScapula=fix,nullspaceBasis=B)
