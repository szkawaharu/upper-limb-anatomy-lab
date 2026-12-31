"""Localized H2 nested chart feasibility at sole remaining 105
middle-trapezius clavicle sample. H4 global candidate stays unchanged
outside source-local coarse-cell box; boundary fine node values from
H4 map, original raw/virtual owner support frozen. Numerical feasibility
only: exact boundary, exact split mixed contact and actual rendering
must follow before acceptance."""
from pathlib import Path
from types import SimpleNamespace
import itertools
from scipy.optimize import minimize
s=Path('research/20261231-1530/middle-owner-support-resolution1530.py').read_text()
exec(compile(s[:s.index("rows=[];prime=")],'last-h2-base','exec'))
gs=Path('research/20261231-1000/component-grid1000.py').read_text();exec(gs[gs.index('def tetra_edges('):gs.index('def metrics(')])
gs=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(gs[gs.index('def met('):gs.index('def proj(')])
tag='middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600';z=np.load(D/(tag+'.npz'));T=z['referenceRotation'];pindex=65075;xp=Pts[pindex];cc=np.floor((xp-z['lo'])/4).astype(int)
# Source-local patch 5 coarse cells per axis. Verify it sits in global.
lo=z['lo']+4*(cc-2);hi=z['lo']+4*(cc+3);h=2.;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;assert (node.min(0)>=z['lo']).all()and(node.max(0)<=z['lo']+(z['n']-1)*4).all()
j0,w0=weights(node,z['lo'],z['n'],4.);Y=np.einsum('ij,ijk->ik',w0,z['field'][j0]);Y0=Y.copy()
ownerPts=np.r_[W[raw],C[w==1].astype(float)/S0];inside=lambda x:np.all((x>=lo)&(x<=hi),axis=1);oc=inside(ownerPts);oj,ow=weights(ownerPts[oc],lo,n,h)
fixed=np.unique(np.r_[np.flatnonzero(((node==lo)|(node==hi)).any(1)),oj[ow>1e-12]])
pj,pw=weights(xp[None],lo,n,h);pick=np.setdiff1d(pj[0][pw[0]>1e-12],fixed);assert len(pick)>0
ia,ib=tetra_edges(n);mask=np.isin(ia,pick).any(1)|np.isin(ib,pick).any(1);free=np.setdiff1d(np.unique(np.r_[ia[mask].ravel(),ib[mask].ravel()]),fixed)
# Restrict local change to target free support and its immediate incident one-ring.
mask=np.isin(ia,free).any(1)|np.isin(ib,free).any(1);AA=ia[mask];BB=ib[mask]
print('patch',lo.tolist(),hi.tolist(),'nodes',len(node),'ownerRows',int(oc.sum()),'fixed',len(fixed),'free',len(free),'targetFreeWeight',float(pw[0][~np.isin(pj[0],fixed)].sum()),'incidentTets',len(AA),flush=True)
Xo=ownerPts[oc];target=(trans(Xo,rig['scapula'])*S0).astype('<f4')
def owner(U):return np.array_equal((np.einsum('ij,ijk->ik',ow,U[oj])*S0).astype('<f4'),target)
assert owner(Y)
def shape(U):
 A=J(U,ia,ib,h);m=met(A);Q0=T.T@A;v=np.linalg.eigvalsh((Q0+Q0.transpose(0,2,1))*.5)[:,0];m.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()));return m
seed=shape(Y);assert not(seed['badTets']or seed['monoBad'])
idx=np.flatnonzero(inside(Pts));j,w=weights(Pts[idx],lo,n,h);baseP=np.einsum('ij,ijk->ik',w,Y[j]);baseLocal=back(baseP,cl);ip=int(np.flatnonzero(idx==pindex)[0])
with nd.Mesh(V,Fb)as M:
 def depth(p):
  ii=np.flatnonzero(((p>=bl)&(p<=bh)).all(1));dd=np.zeros(len(p));uu=np.zeros(len(p),bool)
  if len(ii):
   s,fi,bc,fl,_=M.query(p[ii],threads=3);dd[ii]=np.maximum(-s,0);uu[ii]=(fl!=0)&(np.abs(s)>1e-6)
  return dd,uu
 reserve,u0=depth(Pts[idx]);d0,u=depth(baseLocal);e0=d0-reserve;assert e0[ip]>.1
 def field(x):
  U=Y0.copy();U[free]+=x.reshape(-1,3);return U
 def margin(x):
  U=field(x);A=J(U,AA,BB,h);sv=np.linalg.svd(A,compute_uv=False);de=np.linalg.det(A);Q0=T.T@A;v=np.linalg.eigvalsh((Q0+Q0.transpose(0,2,1))*.5)[:,0]
  return np.r_[sv[:,2]-.5,2-sv[:,0],de-.5,2-de,sv[:,1]*sv[:,2]-.5,2-sv[:,1]*sv[:,0],v-.012]-1e-7
 def residual(x):
  U=field(x);q=back(np.einsum('ij,ijk->ik',pw,U[pj]),cl);dd,_=depth(q);return float(dd[0]-reserve[ip])
 # Linearized reserve guard at nearby source samples that could become
 # adverse in the small movement radius. Independent nonlinear check below.
 near=np.flatnonzero((e0<=.1)&(e0>=-.9)&np.isin(j,free).any(1));Q0=baseLocal[near];ds,fi,bc,fl,_=M.query(Q0,threads=2);v=Q0-np.einsum('ij,ijk->ik',bc,V[Fb[fi]]);nn=np.linalg.norm(v,axis=1);dr=Rotation.from_quat(cl['q']).apply(v/np.maximum(nn[:,None],1e-15)*np.sign(ds[:,None]));good=(fl==0)&(nn>1e-9)&(ds<0)
 from scipy.sparse import coo_matrix
 mp=np.full(len(node),-1,int);mp[free]=np.arange(len(free));Ai=[];Aj=[];Av=[];rhs=[]
 for i,t in enumerate(near):
  if not good[i]:continue
  for q,g0 in zip(mp[j[t]],w[t]):
   if q>=0:
    Ai.extend([len(rhs)]*3);Aj.extend(range(3*q,3*q+3));Av.extend((-g0*dr[i]).tolist())
  rhs.append(max(0.,float(.1-e0[t])-.0001))
 L=coo_matrix((Av,(Ai,Aj)),shape=(len(rhs),3*len(free))).tocsr()
 constraints=[{'type':'ineq','fun':margin},{'type':'ineq','fun':lambda x:.099-residual(x)},{'type':'ineq','fun':lambda x:np.array(rhs)-L@x,'jac':lambda x:-L.toarray()}]
 start=np.zeros(3*len(free));sol=minimize(lambda x:float(np.dot(x,x)),start,method='SLSQP',bounds=[(-.5,.5)]*len(start),constraints=constraints,options={'maxiter':55,'ftol':1e-9})
 U=field(sol.x);m=shape(U);dd,uu=depth(back(np.einsum('ij,ijk->ik',w,U[j]),cl));e=dd-reserve;bad=e>.1;new=int((bad&(e0<=.1)).sum());r={'scope':__doc__,'seed':tag,'targetSampleIndex':pindex,'patchLo':lo.tolist(),'patchHi':hi.tolist(),'fineNodes':len(node),'originalOwnerRowsInside':int(oc.sum()),'fixedSupportNodes':len(fixed),'localFreeNodes':free.tolist(),'solverSuccess':bool(sol.success),'solverMessage':str(sol.message),'targetBeforeExtraMm':float(e0[ip]),'targetAfterExtraMm':float(e[ip]),'patchBadBefore':int((e0>.1).sum()),'patchBadAfter':int(bad.sum()),'newVsPatchWarm':new,'unresolved':int((u0|u|uu).sum()),'ownerFloat32Exact':owner(U),'boundaryNodesUnchanged':bool(np.array_equal(U[fixed],Y0[fixed])),'material':m,'maxNodeChangeMm':float(np.linalg.norm(U-Y0,axis=1).max()),'releaseReady':False}
 print(r,flush=True);(G/'middle-last-local-h2-1600.json').write_text(json.dumps(r,indent=2))
 if owner(U)and not(m['badTets']or m['monoBad'])and new==0 and r['unresolved']==0:
  np.savez_compressed(G/'middle-last-local-h2-1600.npz',lo=lo,n=n,step=h,field=U,referenceRotation=T,fixed=fixed,free=free,base=Y0)
