"""Initialization homotopy on an independently generated regular tetra chart.
The intermediate interpolation is a numerical optimizer, NOT an actual
shoulder path. At t=1 exactly the measured 90-degree rigid owner transforms.
Each accepted initialization has no numerical material failure and explicit
sliding patch proximity/depth checks. Exact final material/shape/contact
certificates remain separate, and no release is authorized.
"""
from pathlib import Path
import importlib.util,numpy as np,json,sys,time,os
from scipy.sparse import diags,coo_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
P=Path('research/20261231-1000');O=Path('../grid1100')
def load(n,f):
 s=importlib.util.spec_from_file_location(n,P/f);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat','component-material1000.py');p=mat.p;g=p.g
def run(mode,h,phase,iters,step=.125):
 c=7;guideWeight=float(os.environ.get('HOMOTOPY_GUIDE','0.0003'));name=f'gcont-g7-{mode}-h{h:g}-p{"".join(map(str,phase))}-gw{guideWeight:g}'
 t0=time.time();lo,n,node,ix,pin,po,sp,V,d1,info=p.constraint(c,mode,h,phase,90);N=len(node)
 assert info['targetResidualMm']<5e-8
 F0=g.F[g.grp[g.F[:,0]]==c];F=np.searchsorted(ix,F0);occ,surface,proof=mat.o.occupancy(g.X0[ix],F,lo,n,h)
 allia,allib=g.tetra_edges(n);active=np.tile(occ.ravel(),6);surf=np.tile(surface.ravel(),6)[active];ia,ib=allia[active],allib[active]
 Kmat=g.graph(ia,ib,N);Kall=g.graph(allia,allib,N);aa=ia.ravel();bb=ib.ravel()
 fac=splu(Kmat+.05*Kall+diags(np.full(N,1e-6)))
 Ct=np.zeros((N,len(V)));Ct[sp]=V.T;P0=fac.solve(Ct);sch=V@P0[sp];ch=cho_factor((sch+sch.T)*.5)
 def lift(v):return P0@cho_solve(ch,v)
 # Recompute exact source barycentric row-space mapping for arbitrary
 # numerical homotopy target. At endpoint verify against original constraint.
 Xpin=g.X[pin];pj,pw=g.weights(Xpin,lo,n,h);B=np.zeros((len(pin),len(sp)))
 for r in range(len(pin)):
  for j,w in zip(pj[r],pw[r]):
   if w>1e-14:B[r,np.searchsorted(sp,j)]+=w
 U,Sv,W=np.linalg.svd(B,full_matrices=False);rank=len(V);assert np.allclose(V,W[:rank],atol=1e-12,rtol=1e-12)
 bp=g.rigs[90];spec={}
 for k,key in [(1,'scapula'),(2,'humerus')]:
  r=bp[key];spec[k]=(Rotation.from_quat(r['q']).as_rotvec(),np.asarray(r['rest'])/g.S,np.asarray(r['p'])/g.S)
 def rigid(k,t):
  if k==0:return Rotation.identity(),np.zeros(3),np.zeros(3)
  rv,x,z=spec[k];return Rotation.from_rotvec(rv*t),x,x+t*(z-x)
 def targets(t):
  dest=Xpin.copy()
  for k in [1,2]:
   r,x,z=rigid(k,t);dest[po==k]=r.apply(Xpin[po==k]-x)+z
   if t==1:dest[po==k]=g.transform(Xpin[po==k],k,bp)
  d=(U[:,:rank].T@dest)/Sv[:rank,None]
  if t==1:assert np.max(np.abs(d-d1))<1e-8;d=d1.copy()
  assert np.max(np.abs(B@(V.T@d)-dest))<5e-8
  return d,dest
 # Source-linked actual visible patch guide. Projection directions and
 # target are fixed from measured 90-degree reference; interpolation only
 # shapes a numerical optimizer, not a proposed intermediate motion.
 data=json.load(open('../cull1030/visible-correspondence1030.json'));cams={x['view']:x['r']['camera']for x in json.load(open('../cull1030/receipt.json'))['boneReferences']};samples=[x for x in data['samples']if x['mode']==mode and x['group']==7 and x['sourceDistanceMm']<=.5]
 srcq=np.array([x['nativePoint']for x in samples])/g.S;goal=np.array([x['stockPosePoint']for x in samples])/g.S;proj=[]
 for x in samples:
  cv=cams[x['view']];yaw=cv['yaw'];pitch=cv['pitch'];z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);proj.append(np.eye(3)-np.outer(z,z))
 proj=np.array(proj);vj,vw=g.weights(srcq,lo,n,h)
 def screen(Y,t):
  Z=np.einsum('ij,ijk->ik',vw,Y[vj]);v=np.einsum('ijk,ik->ij',proj,Z-(srcq+t*(goal-srcq)));cost=float(np.sum(v*v));con=(vw[:,:,None]*2*v[:,None,:]).reshape(-1,3);j=vj.ravel();grad=np.stack([np.bincount(j,weights=con[:,k],minlength=N)for k in range(3)],1)
  return cost,grad
 # Static neutral patch: queries transformed back to source by exact inverse
 # rigid transform; equivalent to querying rotated/translated patch.
 guard=None
 if mode=='slide':
  import vtk
  from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
  from scipy.sparse.csgraph import dijkstra
  ids0=g.ids[(g.grp[g.ids]==c)&(g.owners==1)]
  atlas=json.load(open('research/20261230-0330/atlas-receipt0330.json'));r=next(x for x in atlas['verified']if x['id']=='FMA13395');file=Path('/tmp/atlas0530/FMA13395.stl');assert g.H(file.read_bytes())==r['sha256']
  reader=vtk.vtkSTLReader();reader.SetFileName(str(file));reader.Update();poly=vtk.vtkPolyData();poly.DeepCopy(reader.GetOutput());sv=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);sv=np.c_[-(sv[:,0]+14),1.70/g.S+sv[:,2]-1341,sv[:,1]+72+.08/g.S]
  st=vtk_to_numpy(poly.GetPolys().GetConnectivityArray()).reshape(-1,3)
  def polydata(X,F):
   pp=vtk.vtkPoints();pp.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));ca=vtk.vtkCellArray();ca.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p0=vtk.vtkPolyData();p0.SetPoints(pp);p0.SetPolys(ca);return p0
  def nearest(loc,x):
   v=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d0=vtk.reference(0.);loc.FindClosestPoint(x,v,cell,sub,d0);return np.array(v),int(cell),float(d0)**.5
  s0=polydata(sv,st);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(s0);loc.BuildLocator();near=[nearest(loc,x)for x in g.X[ids0]];sourceDist=np.array([x[2]for x in near]);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(s0);sourceSigned=np.array([di.EvaluateFunction(x)for x in g.X[ids0]])
  start=np.unique(st[np.array([x[1]for x in near])].ravel());E=np.unique(np.sort(st[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);w=np.linalg.norm(sv[E[:,1]]-sv[E[:,0]],axis=1);G=coo_matrix((np.r_[w,w],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(sv),len(sv))).tocsr();geod=dijkstra(G,directed=False,indices=start,min_only=True);keep=geod[st].min(1)<=20;assert keep.any()
  patch=polydata(sv,st[keep]);lp=vtk.vtkStaticCellLocator();lp.SetDataSet(patch);lp.BuildLocator();gj,gw=g.weights(g.X[ids0],lo,n,h);target=sourceDist+.075;signedTarget=-np.maximum(-sourceSigned,0)-.08
  guard={'ids':ids0.tolist(),'patchFaces':int(keep.sum()),'patchSHA':g.H(np.flatnonzero(keep).astype('<u4').tobytes()),'radiusMm':20}
 def slide(Y,t,grad=False):
  if guard is None:return {'slidingOutsideBand':0,'slidingPenetrationOutsideReserve':0,'slidingSeverityMm2':0.},np.zeros_like(Y)
  r,x,z=rigid(1,t);Z=np.einsum('ij,ijk->ik',gw,Y[gj]);Z0=r.inv().apply(Z-z)+x;near=[nearest(lp,v)for v in Z0];N0=np.asarray([a[0]for a in near]);dist=np.asarray([a[2]for a in near]);signed=np.array([di.EvaluateFunction(v)for v in Z0]);bad=np.maximum(dist-target,0);pen=np.maximum(signedTarget-signed,0);gg=2*bad[:,None]*(Z0-N0)/np.maximum(dist[:,None],1e-12)
  if grad:
   for j in np.flatnonzero(pen>0):
    v=[0.,0.,0.];di.EvaluateGradient(Z0[j],v);gg[j]-=2*pen[j]*np.asarray(v)
  con=(gw[:,:,None]*r.apply(gg)[:,None,:]).reshape(-1,3);j=gj.ravel();G=np.stack([np.bincount(j,weights=con[:,k],minlength=N)for k in range(3)],1)
  return {'slidingOutsideBand':int((bad>1e-4).sum()),'slidingPenetrationOutsideReserve':int((pen>1e-4).sum()),'maxSlidingDistanceMm':float(dist.max()),'maxSlidingAdditionalDepthMm':float((np.maximum(-signed,0)-np.maximum(-sourceSigned,0)).max()),'slidingSeverityMm2':float(np.sum(bad**2+pen**2))},G
 def metrics(Y,t):return {**mat.metrics(g.J(Y,ia,ib,h),surf),**slide(Y,t)[0],'visibleGuideRMSmm':float(np.sqrt(screen(Y,t)[0]/len(samples)))}
 def good(q):return not q['badTets'] and not q['slidingOutsideBand'] and not q['slidingPenetrationOutsideReserve']
 def hinge(x,L=.53,H=1.97):
  z=np.minimum(x-L,0)+np.maximum(x-H,0);return z*z,2*z
 def optimize(prev,t,reg=1e-5):
  d,dest=targets(t)
  def field(x):
   Y=x.reshape(N,3).copy();Y[sp]+=V.T@(d-V@Y[sp]);return Y
  def obj(x):
   Y=field(x);J=g.J(Y,ia,ib,h);u,s,v=np.linalg.svd(J,full_matrices=False);det=np.linalg.det(J)
   loss,ds=hinge(s);fun=loss.sum();amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];l1,dlo=hinge(amin);l2,dhi=hinge(amax);dlo*=surf;dhi*=surf;fun+=(l1[surf]+l2[surf]).sum()
   ds[:,0]+=dhi*s[:,1];ds[:,1]+=dhi*s[:,0]+dlo*s[:,2];ds[:,2]+=dlo*s[:,1]
   grad=(u*ds[:,None,:])@v;ld,dd=hinge(det);fun+=ld.sum();C=np.stack([np.cross(J[:,:,1],J[:,:,2]),np.cross(J[:,:,2],J[:,:,0]),np.cross(J[:,:,0],J[:,:,1])],axis=2);grad+=dd[:,None,None]*C
   Z=Y-prev;K=Kall@Z;fun+=reg*np.sum(Z*K)/(h*h);edge=grad.transpose(0,2,1).reshape(-1,3)/h
   G=np.stack([np.bincount(bb,weights=edge[:,k],minlength=N)-np.bincount(aa,weights=edge[:,k],minlength=N)for k in range(3)],1)+2*reg*K/(h*h)
   q,sg=slide(Y,t,True);fun+=10*q['slidingSeverityMm2']/(h*h);G+=10*sg/(h*h);val,vc=screen(Y,t);fun+=guideWeight*val/(h*h);G+=guideWeight*vc/(h*h);G[sp]-=V.T@(V@G[sp]);return float(fun),G.ravel()
  seed=field((prev+lift(d-V@prev[sp])).ravel());best=seed;bestq=metrics(seed,t);i=0
  def key(q):return(q['negativeDetTets'],int(q['badTets']>0),q['sumViolationSquared']if q['badTets']else q['slidingSeverityMm2'],q['slidingSeverityMm2'],q['visibleGuideRMSmm'])
  class Stop(Exception):pass
  def cb(x):
   nonlocal i,best,bestq
   i+=1
   if i%5==0:
    Y=field(x);q=metrics(Y,t)
    if key(q)<key(bestq):best=Y;bestq=q
    if good(q) and key(q)<key(bestq):best=Y;bestq=q
  if True:
   try:
    out=minimize(obj,seed.ravel(),method='L-BFGS-B',jac=True,callback=cb,options={'maxiter':iters,'ftol':1e-12,'gtol':1e-7,'maxls':30,'maxcor':12});Y=field(out.x);q=metrics(Y,t)
    if key(q)<key(bestq):best=Y;bestq=q
   except Stop:pass
  return best,bestq,i
 t=0.;prev=node.copy();assert good(metrics(prev,t));history=[];step0=step
 while t<1-1e-12:
  nxt=min(t+step,1.);Y,q,i=optimize(prev,nxt);ok=good(q);history.append({'t':nxt,'step':step,'acceptedInitialization':ok,'iterations':i,**q})
  print(mode,h,phase,'t',round(nxt,5),'ok',ok,'bad',q['badTets'],'inv',q['negativeDetTets'],'slide',q['slidingOutsideBand'],q['slidingPenetrationOutsideReserve'],'iter',i,'sec',round(time.time()-t0,1),flush=True)
  if ok:prev=Y;t=nxt;step=min(step0,step*1.5)
  else:
   step/=2
   if step<1/128:break
 end=metrics(prev,t);meta={'scope':__doc__,'mode':mode,'h':h,'phase':phase,'reached':t,'finalMaterialNumerical':end,'guard':guard,'sourceOccupancy':proof,'guideWeight':guideWeight,'screenSamples':len(samples),'constraint':info,'history':history,'seconds':time.time()-t0,'releaseReady':False}
 if t==1:
  j,w=g.weights(g.X[ix],lo,n,h);v=np.einsum('ij,ijk->ik',w,prev[j]);pos=(v*g.S).astype('<f4');_,dest=targets(1.);I=np.searchsorted(ix,pin);meta['pinFloat32Exact']=bool(np.array_equal(pos[I],(dest*g.S).astype('<f4')));meta['fieldSHA']=g.H(prev.tobytes());meta['positionSHA']=g.H(pos.tobytes())
  np.savez_compressed(O/f'{name}.npz',lo=lo,n=n,step=h,field=prev,sourceIndices=ix,position=pos,retained=occ,boundary=surface)
 (O/f'{name}.json').write_text(json.dumps(meta,indent=2));print('DONE',name,t,end,flush=True);return meta
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]),tuple(map(int,sys.argv[3])),int(sys.argv[4]),float(sys.argv[5]) if len(sys.argv)>5 else .125)
