"""Optimize the exact H4 owner-equation null direction at original105.
Use only 3-dimensional displacement along proven two-node basis, and
all material constraints of incident tetrahedra. Independent global
shape, owner bytes and source-relative bone samples are then checked."""
from pathlib import Path
s=Path('research/20261231-1530/middle-h4-nullfit1530.py').read_text();exec(compile(s[:s.index('with nd.Mesh(V,Fb) as M:')],'h4-null-opt-setup','exec'))
from scipy.optimize import minimize
active=np.any(np.abs(B[ia])+np.abs(B[ib])>0,axis=1);AA=ia[active];BB=ib[active];assert len(AA)>0
def margin(v):
 U=Y+B[:,None]*v;A=J(U,AA,BB,h);sv=np.linalg.svd(A,compute_uv=False);de=np.linalg.det(A);pmin=sv[:,1]*sv[:,2];pmax=sv[:,0]*sv[:,1];Z=T.T@A;mono=np.linalg.eigvalsh((Z+Z.transpose(0,2,1))*.5)[:,0]
 return np.r_[sv[:,2]-.5,2-sv[:,0],de-.5,2-de,pmin-.5,2-pmax,mono-.012]-1e-6
with nd.Mesh(V,Fb) as M:
 def dep(p):
  ii=np.flatnonzero(((p>=bl)&(p<=bh)).all(1));d=np.zeros(len(p));u=np.zeros(len(p),bool)
  if len(ii):
   ds,_,_,fl,_=M.query(p[ii],threads=2);d[ii]=np.maximum(-ds,0);u[ii]=(fl!=0)&(np.abs(ds)>1e-6)
  return d,u
 reserve,u0=dep(Pts);dd,u=dep(L0);extra0=dd-reserve
 ds,fi,bc,fl,wi=M.query(L0[sel],threads=2);nearest=np.einsum('ij,ijk->ik',bc,V[Fb[fi]]);dirs=nearest-L0[sel];dirs/=np.linalg.norm(dirs,axis=1)[:,None];rot=Rotation.from_quat(cl['q']);v0=rot.apply(dirs).mean(0);v0/=np.linalg.norm(v0)
 def residual(v):
  p=back(P0[sel]+co[sel,None]*v,cl);d,_=dep(p);return d-reserve[sel]
 # minimize max residual, slack acts as objective, then prefer small norm
 # subject to all incident material and exact existing owner equations.
 results=[]
 for init in [v0*.5,v0*1.5,rot.apply(dirs[-1])*1.5]:
  x=np.r_[init,residual(init).max()]
  sol=minimize(lambda x:x[3]+1e-4*np.dot(x[:3],x[:3]),x,method='SLSQP',bounds=[(-3,3)]*3+[(-1,3)],constraints=[{'type':'ineq','fun':lambda x:margin(x[:3])},{'type':'ineq','fun':lambda x:x[3]-residual(x[:3])}],options={'maxiter':80,'ftol':1e-9})
  v=sol.x[:3];U=Y+B[:,None]*v;mat=shape(U);depth,u1=dep(back(point(U),cl));e=depth-reserve;bad=e>.1;res={'solverSuccess':bool(sol.success),'message':str(sol.message),'v':v.tolist(),'minLocalMargin':float(margin(v).min()),'material':mat,'ownerFloat32Exact':owner(U),'targetDepthExtraMm':e[sel].tolist(),'targetAdverse':int(bad[sel].sum()),'adverse':int(bad.sum()),'newVsWarm':int((bad&(extra0<=.1)).sum()),'unresolved':int((u0|u1).sum())}
  results.append((res,U));print(res,flush=True)
 # Accept only independently checked global gates and no new adverse samples;
 # the target improvement does not mean whole-body acceptance.
 candidates=[(r,U)for r,U in results if good(r['material']) and r['ownerFloat32Exact']and r['newVsWarm']==r['unresolved']==0]
 o={'scope':__doc__,'initialAdverse':int((extra0>.1).sum()),'initialTarget':extra0[sel].tolist(),'incidentTets':int(active.sum()),'trials':[r for r,U in results],'releaseReady':False}
 if candidates:
  r,U=min(candidates,key=lambda x:(x[0]['targetAdverse'],x[0]['adverse'],max(x[0]['targetDepthExtraMm'])))
  o['best']=r;tag='middle-a105-h4-nullopt1530';np.savez_compressed(D/(tag+'.npz'),lo=lo,n=n,step=h,field=U,referenceRotation=T,pinScapula=fix,nullspaceBasis=B)
 (G/'middle-a105-h4-nullopt1530.json').write_text(json.dumps(o,indent=2))
