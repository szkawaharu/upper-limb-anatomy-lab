"""Material-local component lattice diagnostic with conservative exact
source occupancy. Actual material remains under the unchanged .5–2
singular/determinant gate; exact surface AABB cells also use sufficient
all-plane area limits. Proven empty-space cells receive only smoothness
regularization. Original owner pins and all 70 exact seam links preserved.
ADMM failure is not an infeasibility proof. No contact or release claim."""
from pathlib import Path
import importlib.util,numpy as np,json,sys,time
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
def load(name,file):
 s=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file));m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
p=load('pin','component-grid-pin1000.py');area=load('area','component-grid-area1000.py');o=load('occ','material-occupancy1000.py');g=p.g;O=g.O
def metrics(A,surf):
 s=np.linalg.svd(A,compute_uv=False);det=np.linalg.det(A);amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];bad=(s[:,-1]<.5)|(s[:,0]>2)|(det<.5)|(det>2);bad2=surf&((amin<.5)|(amax>2));b=bad|bad2
 # Severity keeps tiny violations ahead of folded fields, in addition to count.
 severity=np.maximum(.5-s[:,-1],0)**2+np.maximum(s[:,0]-2,0)**2+np.maximum(.5-det,0)**2+np.maximum(det-2,0)**2+surf*(np.maximum(.5-amin,0)**2+np.maximum(amax-2,0)**2)
 return {'badTets':int(b.sum()),'materialBadTets':int(bad.sum()),'boundaryAreaBadTets':int(bad2.sum()),'minSingular':float(s[:,-1].min()),'maxSingular':float(s[:,0].max()),'minDet':float(det.min()),'maxDet':float(det.max()),'boundaryMinPlaneArea':float(amin[surf].min()),'boundaryMaxPlaneArea':float(amax[surf].max()),'sumViolationSquared':float(severity.sum()),'negativeDetTets':int((det<=0).sum())}
def run(c,m,h,phase,a,iters,lam,seedKind='rigid'):
 t0=time.time();lo,n,node,ix,pin,po,support,V,d,info=p.constraint(c,m,h,phase,a);N=len(node);name=f'mat-g{c}-{m}-a{a}-h{h:g}-p{"".join(map(str,phase))}-l{lam:g}-{seedKind}'
 meta={**info,'group':c,'mode':m,'angle':a,'stepMm':h,'phase':phase,'lambdaOutside':lam,'seedKind':seedKind,'releaseReady':False}
 if info['targetResidualMm']>5e-8:return {**meta,'status':'inconsistent pin equations'}
 F0=g.F[g.grp[g.F[:,0]]==c];F=np.searchsorted(ix,F0);occ,surface,proof=o.occupancy(g.X0[ix],F,lo,n,h);allia,allib=g.tetra_edges(n);active=np.tile(occ.ravel(),6);surf=np.tile(surface.ravel(),6)[active];ia,ib=allia[active],allib[active]
 Kmat=g.graph(ia,ib,N);Kall=g.graph(allia,allib,N);aa=ia.ravel();bb=ib.ravel();mu=1e-6;fac=splu(Kmat+lam*Kall+diags(np.full(N,mu)))
 Ct=np.zeros((N,len(V)));Ct[support]=V.T;P0=fac.solve(Ct);ch=cho_factor((V@P0[support]+(V@P0[support]).T)*.5)
 def solve(rhs,target):
  z=fac.solve(rhs);z+=P0@cho_solve(ch,target-V@z[support]);return z
 b0=g.rigs[a];Xpin=g.X[pin];Ypin=np.empty_like(Xpin)
 for k in [0,1,2]:Ypin[po==k]=g.transform(Xpin[po==k],k,b0)
 x0=Xpin.mean(0);y0=Ypin.mean(0);u,s0,v=np.linalg.svd((Xpin-x0).T@(Ypin-y0));T=v.T@u.T
 if np.linalg.det(T)<0:v[-1]*=-1;T=v.T@u.T
 ref=(node-x0)@T.T+y0
 if len(np.unique(po))==1:ref=g.transform(node,int(po[0]),b0)
 # A constrained harmonic displacement about rigid reference; outside field
 # smoothness has no material gate and cannot hide rejected active tetra.
 Y0=ref+solve(np.zeros_like(node),d-V@ref[support]);Y=Y0.copy()
 if seedKind=='weights':
  Wpin=np.zeros((len(pin),3));Wpin[np.arange(len(pin)),po]=1
  # same pin equation basis but target scalar weights, recompute exact rows.
  idx,w=g.weights(g.X[pin],lo,n,h);B=np.zeros((len(pin),len(support)))
  for row in range(len(pin)):
   for j,z in zip(idx[row],w[row]):
    if z>1e-14:B[row,np.searchsorted(support,j)]+=z
  uu,ss,vv=np.linalg.svd(B,full_matrices=False);rank=len(V);dw=(uu[:,:rank].T@Wpin)/ss[:rank,None]
  W=solve(np.zeros((N,3)),dw);W=W/np.sum(W,axis=1,keepdims=True);W=np.clip(W,0,1);W=W/W.sum(1,keepdims=True)
  # Bone-transform blend seed only; exact pin projection follows.
  Z=np.zeros_like(node)
  for k in [0,1,2]:Z+=W[:,k,None]*g.transform(node,k,b0)
  Y=Z+solve(np.zeros_like(node),d-V@Z[support]);Y0=Y.copy()
 # ARAP initialization with same pin equations, 30 local rotations.
 if seedKind=='arap':
  for _ in range(30):
   A=g.J(Y,ia,ib,h);u,s,v=np.linalg.svd(A);ng=np.linalg.det(u@v)<0;u[ng,:,-1]*=-1;C=u@v
   target=C.transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=target[:,k],minlength=N)-np.bincount(aa,weights=target[:,k],minlength=N)for k in range(3)],1)
   Y=solve(rhs+lam*Kall@ref+mu*ref,d)
  Y0=Y.copy()
 base=metrics(g.J(Y,ia,ib,h),surf);best=base;bestY=Y.copy();bestIt=0;history=[{'it':0,**base}];D=np.zeros((len(ia),3,3))
 def score(x):return (x['negativeDetTets'],x['sumViolationSquared'],x['badTets'])
 for it in range(1,iters+1):
  A=g.J(Y,ia,ib,h);C=np.empty_like(A);C[surf]=area.proj((A+D)[surf]);C[~surf]=g.project((A+D)[~surf]) if (~surf).any()else np.empty((0,3,3))
  target=(C-D).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=target[:,k],minlength=N)-np.bincount(aa,weights=target[:,k],minlength=N)for k in range(3)],1)
  Y=solve(rhs+lam*Kall@ref+mu*Y0,d);A=g.J(Y,ia,ib,h);D+=A-C
  if it%5==0 or it==iters:
   met=metrics(A,surf);history.append({'it':it,'residualRms':float(np.sqrt(np.mean((A-C)**2))),**met})
   if score(met)<score(best):best=met;bestY=Y.copy();bestIt=it
   if not met['badTets']:break
 j,w=g.weights(g.X[ix],lo,n,h);V0=np.einsum('ij,ijk->ik',w,bestY[j]);pos=(V0*g.S).astype('<f4');I=np.searchsorted(ix,pin);want=g.X0[pin].copy()
 for k in [0,1,2]:
  sl=po==k;want[sl]=(Ypin[sl]*g.S).astype('<f4')
 e=np.linalg.norm(V0[I]-Ypin,axis=1);src=g.X[F0];dst=pos.astype(float)[F]/g.S;norm=lambda x:np.linalg.norm(x,axis=-1)
 er=norm(dst-dst[:,[1,2,0]])/norm(src-src[:,[1,2,0]]);ar=norm(np.cross(dst[:,1]-dst[:,0],dst[:,2]-dst[:,0]))/norm(np.cross(src[:,1]-src[:,0],src[:,2]-src[:,0]))
 q={**meta,'status':'diagnostic','occupancy':proof,'activeTets':len(ia),'surfaceTets':int(surf.sum()),'initial':base,'best':best,'bestIt':bestIt,'history':history,'originalPinFloat32Exact':bool(np.array_equal(pos[I],want)),'pinEncodingMismatches':int(np.any(pos[I]!=want,axis=1).sum()),'maxPinErrMm':float(e.max()),'sourceChordEdgeFail':int(((er<.5)|(er>2)).sum()),'sourceChordAreaFail':int(((ar<.5)|(ar>2)).sum()),'sourceChordMinEdge':float(er.min()),'sourceChordMaxEdge':float(er.max()),'positionSHA':g.H(pos.tobytes()),'fieldSHA':g.H(bestY.tobytes()),'seconds':time.time()-t0}
 np.savez_compressed(O/f'{name}.npz',lo=lo,n=n,step=h,field=bestY,sourceIndices=ix,position=pos,retained=occ,boundary=surface);(O/f'{name}.json').write_text(json.dumps(q,indent=2));return q
if __name__=='__main__':
 q=run(int(sys.argv[1]),sys.argv[2],float(sys.argv[3]),tuple(map(int,sys.argv[4])),int(sys.argv[5]),int(sys.argv[6]),float(sys.argv[7]),sys.argv[8] if len(sys.argv)>8 else 'rigid');print({k:v for k,v in q.items()if k!='history'},flush=True)
