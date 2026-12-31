"""Spatially attenuate a proposed displacement FROM independently checked
seed, rather than adopting an invalid iterate. Localized material/depth
violations reduce only the implicated source lattice support and a
neighbor ring. No accepted geometry criterion is relaxed. Numerical
proposal only: exact independent gate still required."""
def repairProposal(Uraw,limit=32):
 delta=np.clip(Uraw-Y0,-trust,trust);delta[fixed]=0
 a=np.ones(N);a[fixed]=0
 # Source tetra adjacency, used only to smooth attenuation transition.
 e=np.unique(np.sort(np.c_[ia.ravel(),ib.ravel()],axis=1),axis=0);ea,eb=e[:,0],e[:,1]
 def badTets(U):
  zz=g.J(U,ia,ib,h);sv=np.linalg.svd(zz,compute_uv=False);det=np.linalg.det(zz);amin=sv[:,1]*sv[:,2];amax=sv[:,0]*sv[:,1];M=T.T@zz;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0]
  bad=(sv[:,-1]<.5)|(sv[:,0]>2)|(det<.5)|(det>2)|(amin<.5)|(amax>2)|(ev<.012)
  return np.flatnonzero(bad)
 def reduce(ids,hard=False):
  ids=np.unique(ids);ids=ids[~np.isin(ids,fixed)]
  if not len(ids):return False
  mark=np.zeros(N,bool);mark[ids]=True
  near=np.unique(np.r_[ea[mark[eb]],eb[mark[ea]]]);near=near[~np.isin(near,np.r_[fixed,ids])]
  a[ids]*=0 if hard else .52
  a[near]*=.82
  a[a<.012]=0.
  return True
 hist=[]
 for k0 in range(limit):
  U=Y0+a[:,None]*delta;U[fixed]=Y0[fixed]
  bad=badTets(U)
  if len(bad):
   ids=np.unique(np.r_[ia[bad].ravel(),ib[bad].ravel()])
   hist.append(dict(iteration=k0,materialBad=len(bad),nodesChanged=int((a>0).sum()),meanAttenuation=float(a[free].mean())))
   if not reduce(ids,hard=k0>18):break
   continue
  # Independently checked initial source surface points; include all bone
  # witnesses in active trust range, stricter .0999 sample target.
  fail=[];worst=0;count=0
  for b,j,w,res in denseGuard.current:
   P=np.einsum('ij,ijk->ik',w,U[j]);d,_,_,flags=b.query(b.back(P));dep=np.maximum(-d,0)-res;worst=max(worst,float(dep.max(initial=0)))
   sel=np.flatnonzero((dep>.0998)|((flags!=0)&(np.abs(d)>1e-6)))
   if len(sel):fail.extend(j[sel].ravel());count+=len(sel)
  # Every known high-resolution parent witness remains a distinct guard.
  v=adaptive.metric(U)
  if v['maxExtraMm']>.094:
   P=np.einsum('ij,ijk->ik',adaptive.w,U[adaptive.j]);d,_,_,_ =adaptive.b.query(adaptive.b.back(P));dep=np.maximum(-d,0)-adaptive.reserve;sel=dep>.094;fail.extend(adaptive.j[sel].ravel());count+=int(sel.sum())
  hist.append(dict(iteration=k0,materialBad=0,denseNearMargin=count,maxDenseExtraMm=worst,adaptiveMax=v['maxExtraMm'],meanAttenuation=float(a[free].mean())))
  if not count:return U,hist
  if not reduce(np.asarray(fail,int),hard=k0>18):break
 return None,hist
