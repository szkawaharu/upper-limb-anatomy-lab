"""Independent constrained material-local chart solver with exploratory sliding patch, analytical SVD, area
and determinant violation gradients, exact pin-row-space projection.
Heuristic only; zero accepted only after independent exact dyadic material,
source conforming shape and actual contact checks."""
from pathlib import Path
import importlib.util,numpy as np,json,sys,time
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
def load(n,f):
 s=importlib.util.spec_from_file_location(n,Path(__file__).with_name(f));m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat','component-material1000.py');p=mat.p;g=p.g;O=g.O
def run(c,m,h,phase,a,iters,lam,seed,radius,cw):
 t0=time.time();lo,n,node,ix,pin,po,support,V,d,info=p.constraint(c,m,h,phase,a);N=len(node);name=f'slideguard-g{c}-{m}-a{a}-h{h:g}-p{"".join(map(str,phase))}-l{lam:g}-{seed}-r{radius:g}-cw{cw:g}'
 meta={**info,'group':c,'mode':m,'angle':a,'stepMm':h,'phase':phase,'lambdaOutside':lam,'seedKind':seed,'patchRadiusMm':radius,'slidingWeight':cw,'releaseReady':False}
 if info['targetResidualMm']>5e-8:return {**meta,'status':'inconsistent pin equations'}
 F0=g.F[g.grp[g.F[:,0]]==c];F=np.searchsorted(ix,F0);occ,surface,proof=mat.o.occupancy(g.X0[ix],F,lo,n,h);allia,allib=g.tetra_edges(n);active=np.tile(occ.ravel(),6);surf=np.tile(surface.ravel(),6)[active];ia,ib=allia[active],allib[active]
 Kmat=g.graph(ia,ib,N);Kall=g.graph(allia,allib,N);aa=ia.ravel();bb=ib.ravel();fac=splu(Kmat+.05*Kall+diags(np.full(N,1e-6)))
 Ct=np.zeros((N,len(V)));Ct[support]=V.T;P0=fac.solve(Ct);Sch=V@P0[support];ch=cho_factor((Sch+Sch.T)*.5)
 def solve(rhs,target):
  z=fac.solve(rhs);z+=P0@cho_solve(ch,target-V@z[support]);return z
 b0=g.rigs[a];Xpin=g.X[pin];Ypin=np.empty_like(Xpin)
 for k in [0,1,2]:Ypin[po==k]=g.transform(Xpin[po==k],k,b0)
 x0=Xpin.mean(0);y0=Ypin.mean(0);u,s0,v=np.linalg.svd((Xpin-x0).T@(Ypin-y0));T=v.T@u.T
 if np.linalg.det(T)<0:v[-1]*=-1;T=v.T@u.T
 ref=(node-x0)@T.T+y0
 if seed=='identity':ref=node.copy()
 if len(np.unique(po))==1:ref=g.transform(node,int(po[0]),b0)
 Y0=ref+solve(np.zeros_like(node),d-V@ref[support])
 if seed=='arap':
  Y=Y0.copy()
  for _ in range(40):
   A=g.J(Y,ia,ib,h);u,s,v=np.linalg.svd(A);neg=np.linalg.det(u@v)<0;u[neg,:,-1]*=-1;C=u@v;target=C.transpose(0,2,1).reshape(-1,3)*h
   rhs=np.stack([np.bincount(bb,weights=target[:,k],minlength=N)-np.bincount(aa,weights=target[:,k],minlength=N)for k in range(3)],1)
   Y=solve(rhs+.05*Kall@ref+1e-6*ref,d)
  Y0=Y
 # 38 uncertain source restraints are not fixed in slide. Seek same-body
 # surface proximity in exploratory geodesic patch around original modeled
 # scapular contact; no clinical claim of patch size or actual sliding path.
 import vtk
 from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
 from scipy.sparse import coo_matrix
 from scipy.sparse.csgraph import dijkstra
 ids0=g.ids[(g.grp[g.ids]==c)&(g.owners==1)];assert m=='slide' and len(ids0)>0
 atlas=json.load(open('research/20261230-0330/atlas-receipt0330.json'));r=next(x for x in atlas['verified']if x['id']=='FMA13395')
 file=Path('/tmp/atlas0530/FMA13395.stl');assert g.H(file.read_bytes())==r['sha256']
 reader=vtk.vtkSTLReader();reader.SetFileName(str(file));reader.Update();poly=vtk.vtkPolyData();poly.DeepCopy(reader.GetOutput());sv=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);sv=np.c_[-(sv[:,0]+14),1.70/g.S+sv[:,2]-1341,sv[:,1]+72+.08/g.S]
 st=vtk_to_numpy(poly.GetPolys().GetConnectivityArray()).reshape(-1,3)
 def polydata(X,F):
  p0=vtk.vtkPolyData();pp=vtk.vtkPoints();pp.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));p0.SetPoints(pp);ca=vtk.vtkCellArray();ca.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p0.SetPolys(ca);return p0
 s0=polydata(sv,st);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(s0);loc.BuildLocator()
 def nearest(loc,x):
  v=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d0=vtk.reference(0.);loc.FindClosestPoint(x,v,cell,sub,d0);return np.array(v),int(cell),float(d0)**.5
 near=[nearest(loc,x)for x in g.X[ids0]];sourceDist=np.array([x[2]for x in near]);sourceDi=vtk.vtkImplicitPolyDataDistance();sourceDi.SetInput(s0);sourceSigned=np.array([sourceDi.EvaluateFunction(x)for x in g.X[ids0]]);start=np.unique(st[np.array([x[1]for x in near])].ravel());E=np.unique(np.sort(st[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);w=np.linalg.norm(sv[E[:,1]]-sv[E[:,0]],axis=1);G=coo_matrix((np.r_[w,w],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(sv),len(sv))).tocsr()
 geod=dijkstra(G,directed=False,indices=start,min_only=True);keep=geod[st].min(1)<=radius;assert keep.any()
 posedSv=g.transform(sv,1,b0);full=polydata(posedSv,st);fullDi=vtk.vtkImplicitPolyDataDistance();fullDi.SetInput(full);signedTarget=-np.maximum(-sourceSigned,0)-.08;patch=polydata(posedSv,st[keep]);lp=vtk.vtkStaticCellLocator();lp.SetDataSet(patch);lp.BuildLocator();pj,pw=g.weights(g.X[ids0],lo,n,h);target=sourceDist+.075
 def sliding(Y):
  Z=np.einsum('ij,ijk->ik',pw,Y[pj]);near=[nearest(lp,x)for x in Z];N0=np.asarray([x[0]for x in near]);dist=np.asarray([x[2]for x in near]);signed=np.array([fullDi.EvaluateFunction(x)for x in Z]);return Z,N0,dist,signed
 if seed=='guide':
  # Fresh independent guide: temporarily include ambiguous point targets in
  # harmonic initialization only; project back to true slide pin equations.
  _,_,_,_,_,_,sp1,V1,d1,inf=p.constraint(c,'fixed',h,phase,a);assert inf['targetResidualMm']<5e-8
  C1=np.zeros((N,len(V1)));C1[sp1]=V1.T;P1=fac.solve(C1);ch1=cho_factor((V1@P1[sp1]+(V1@P1[sp1]).T)*.5)
  guide=ref+P1@cho_solve(ch1,d1-V1@ref[sp1]);Y0=guide+solve(np.zeros_like(node),d-V@guide[support])
 def field(x):
  Y=x.reshape(N,3).copy();Y[support]+=V.T@(d-V@Y[support]);return Y
 def project_grad(G):
  G[support]-=V.T@(V@G[support]);return G
 def hinge(x,L=.515,H=1.985):
  z=np.minimum(x-L,0)+np.maximum(x-H,0);return z*z,2*z
 def allmet(Y):
  z,ne,dist,signed=sliding(Y);bad=np.maximum(dist-target,0);penetration=np.maximum(signedTarget-signed,0);return {**mat.metrics(g.J(Y,ia,ib,h),surf),'slidingOutsideBand':int((bad>1e-4).sum()),'slidingPenetrationOutsideReserve':int((penetration>1e-4).sum()),'maxSlidingDistanceMm':float(dist.max()),'maxSlidingAdditionalDepthMm':float((np.maximum(-signed,0)-np.maximum(-sourceSigned,0)).max()),'slidingSeverityMm2':float(np.sum(bad**2+penetration**2))}
 stats=[];bestY=field(Y0.ravel());base=allmet(bestY);best=base;bestIt=0;i=0;reg=lam
 def score(v):return (v['negativeDetTets'],int(v['badTets']>0),v['sumViolationSquared'] if v['badTets'] else v['slidingSeverityMm2'],v['slidingSeverityMm2'])
 def obj(x):
  Y=field(x);J=g.J(Y,ia,ib,h);u,s,v=np.linalg.svd(J,full_matrices=False);det=np.linalg.det(J)
  loss,ds=hinge(s);fun=loss.sum()
  # all-plane area bounds at source-surface AABB cells only
  amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];l1,d1=hinge(amin);l2,d2=hinge(amax);d1*=surf;d2*=surf;fun+=(l1[surf]+l2[surf]).sum()
  ds[:,0]+=d2*s[:,1];ds[:,1]+=d2*s[:,0]+d1*s[:,2];ds[:,2]+=d1*s[:,1]
  grad=(u*ds[:,None,:])@v
  ld,dd=hinge(det);fun+=ld.sum();C=np.stack([np.cross(J[:,:,1],J[:,:,2]),np.cross(J[:,:,2],J[:,:,0]),np.cross(J[:,:,0],J[:,:,1])],axis=2);grad+=dd[:,None,None]*C
  # regularize exterior smoothly about rigid reference, tiny lambda on all edges.
  Z=Y-ref;K=Kall@Z;fun+=reg*np.sum(Z*K)/(h*h);edgeGrad=grad.transpose(0,2,1).reshape(-1,3)/h
  G=np.stack([np.bincount(bb,weights=edgeGrad[:,k],minlength=N)-np.bincount(aa,weights=edgeGrad[:,k],minlength=N)for k in range(3)],1)+2*reg*K/(h*h)
  Z,ne,dist,signed=sliding(Y);bad=np.maximum(dist-target,0);pen=np.maximum(signedTarget-signed,0);fun+=cw*np.sum(bad*bad+pen*pen)/(h*h)
  gg=2*cw*bad[:,None]*(Z-ne)/np.maximum(dist[:,None],1e-12)/(h*h)
  for j in np.flatnonzero(pen>0):
   grad=[0.,0.,0.];fullDi.EvaluateGradient(Z[j],grad);gg[j]-=2*cw*pen[j]*np.asarray(grad)/(h*h)
  con=(pw[:,:,None]*gg[:,None,:]).reshape(-1,3);j=pj.ravel();G+=np.stack([np.bincount(j,weights=con[:,k],minlength=N)for k in range(3)],1)
  return float(fun),project_grad(G).ravel()
 class Done(Exception):pass
 def callback(x):
  nonlocal i,best,bestY,bestIt
  i+=1
  if i%5==0:
   Y=field(x);me=allmet(Y);stats.append({'it':i,**me})
   if score(me)<score(best):best=me;bestY=Y.copy();bestIt=i
   if not me['badTets'] and not me['slidingOutsideBand'] and not me['slidingPenetrationOutsideReserve']:raise Done
 x=Y0.ravel()
 for k in range(3):
  reg=lam*(.05**k)
  try:
   res=minimize(obj,x,method='L-BFGS-B',jac=True,callback=callback,options={'maxiter':iters,'ftol':1e-12,'gtol':1e-7,'maxls':30,'maxcor':10});x=res.x
   Y=field(x);me=allmet(Y);stats.append({'it':i,'stage':k,**me})
   if score(me)<score(best):best=me;bestY=Y.copy();bestIt=i
   if not best['badTets'] and not best['slidingOutsideBand'] and not best['slidingPenetrationOutsideReserve']:break
   # continuation of the same numerical optimization, not a new accepted pose or release.
  except Done:break
 j,w=g.weights(g.X[ix],lo,n,h);V0=np.einsum('ij,ijk->ik',w,bestY[j]);pos=(V0*g.S).astype('<f4');I=np.searchsorted(ix,pin);want=g.X0[pin].copy()
 for k in [0,1,2]:
  sl=po==k;want[sl]=(Ypin[sl]*g.S).astype('<f4')
 e=np.linalg.norm(V0[I]-Ypin,axis=1);src=g.X[F0];dst=pos.astype(float)[F]/g.S;norm=lambda x:np.linalg.norm(x,axis=-1)
 er=norm(dst-dst[:,[1,2,0]])/norm(src-src[:,[1,2,0]]);ar=norm(np.cross(dst[:,1]-dst[:,0],dst[:,2]-dst[:,0]))/norm(np.cross(src[:,1]-src[:,0],src[:,2]-src[:,0]))
 q={**meta,'status':'diagnostic','occupancy':proof,'releasedPoints':len(ids0),'patchTriangles':int(keep.sum()),'sourcePointIds':ids0.tolist(),'sourceNearestDistanceMm':sourceDist.tolist(),'patchCellSHA':g.H(np.flatnonzero(keep).astype('<u4').tobytes()),'activeTets':len(ia),'surfaceTets':int(surf.sum()),'initial':base,'best':best,'bestIt':bestIt,'history':stats,'originalPinFloat32Exact':bool(np.array_equal(pos[I],want)),'pinEncodingMismatches':int(np.any(pos[I]!=want,axis=1).sum()),'maxPinErrMm':float(e.max()),'sourceChordEdgeFail':int(((er<.5)|(er>2)).sum()),'sourceChordAreaFail':int(((ar<.5)|(ar>2)).sum()),'sourceChordMinEdge':float(er.min()),'sourceChordMaxEdge':float(er.max()),'positionSHA':g.H(pos.tobytes()),'fieldSHA':g.H(bestY.tobytes()),'seconds':time.time()-t0}
 np.savez_compressed(O/f'{name}.npz',lo=lo,n=n,step=h,field=bestY,sourceIndices=ix,position=pos,retained=occ,boundary=surface);(O/f'{name}.json').write_text(json.dumps(q,indent=2));return q
if __name__=='__main__':
 q=run(int(sys.argv[1]),sys.argv[2],float(sys.argv[3]),tuple(map(int,sys.argv[4])),int(sys.argv[5]),int(sys.argv[6]),float(sys.argv[7]),sys.argv[8],float(sys.argv[9]),float(sys.argv[10]));print({k:v for k,v in q.items()if k!='history'},flush=True)
