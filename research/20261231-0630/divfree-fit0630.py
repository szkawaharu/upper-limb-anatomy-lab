"""Fit common compact divergence-free velocity field to stock-near 135°
middle-deltoid surface repair. Analytic curl field has zero divergence;
numerically integrated vertex map, not tissue validation/continuous contact."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,eye,vstack
from scipy.sparse.linalg import lsqr
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0630/results');S=.00555
H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1)
X=np.fromfile(R/'v60DeltMid-rest.bin','<f4').reshape(-1,3).astype(float)/S;Q=np.fromfile(R.parent/'v60DeltMid-135.f32','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/'v60DeltMid-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/'v60DeltMid-weights.bin','<f4');C=(w==0)|(w==1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
target=np.fromfile(O/'v60DeltMid-patch17-135.f32','<f4').reshape(-1,3).astype(float)/S;delta=target-Q;changed=N(delta)>0;active=np.flatnonzero(~C);vis=np.array(json.load(open('work0600/results/deltoid-stock-and-raw0600.json'))['visibleBadSourceIDs'],int)
def metric(V):
 e=N(V[E[:,1]]-V[E[:,0]])/L;a=N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/A
 return e,a
e0,a0=metric(Q);G0=np.r_[e0,a0];low=np.minimum(.5,G0);high=np.maximum(2,G0);bad0=(G0<.5)|(G0>2);visible=vis[((a0<.5)|(a0>2))[vis]]
M=[]
for i in range(3):
 for j in range(3):
  if i!=j:z=np.zeros((3,3));z[i,j]=1;M.append(z)
M.extend([np.diag([1.,-1.,0.])/np.sqrt(2),np.diag([1.,1.,-2.])/np.sqrt(6)]);M=np.array(M);Bdim=11
def weights(V,c,r):
 q=V-c;L=N(q);inner=.2*r;u=np.clip((L-inner)/(r-inner),0,1);w=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(r-inner);g=np.divide(q,L[:,None],out=np.zeros_like(q),where=L[:,None]>0)*dw[:,None]
 W=(w+.5*np.sum(g*q,1))[:,None,None]*np.eye(3)[None]-.5*q[:,:,None]*g[:,None,:]
 v=np.einsum('kij,nj->nki',M,q)/r;pot=-np.cross(q[:,None,:],v)/3.;aff=w[:,None,None]*v+np.cross(g[:,None,:],pot)
 return np.concatenate([W,aff.transpose(0,2,1)],axis=2)
spacing=float(sys.argv[1]);radius=float(sys.argv[2]);tag=f'divfree-{spacing:g}-{radius:g}'
seed=np.flatnonzero(changed&~C);cells=np.floor(Q[seed]/spacing).astype(int);_,inv=np.unique(cells,axis=0,return_inverse=True);center=[]
for i in range(inv.max()+1):
 p=Q[seed[inv==i]];center.append(p[np.argmin(N(p-p.mean(0)))])
center=np.array(center);rad=np.minimum(radius,.9*cKDTree(Q[C]).query(center)[0]);good=rad>.1;center=center[good];rad=rad[good];K=len(center);n=Bdim*K
print('basis',tag,K,n,'changed',len(seed),flush=True)
def matrix(V):
 tree=cKDTree(V);rr=[];cc=[];vv=[]
 for i,(c,r) in enumerate(zip(center,rad)):
  ii=np.asarray(tree.query_ball_point(c,r),int)
  if not len(ii):continue
  W=weights(V[ii],c,r);rr.append(np.broadcast_to(3*ii[:,None,None]+np.arange(3)[None,:,None],W.shape).ravel());cc.append(np.broadcast_to(Bdim*i+np.arange(Bdim)[None,None,:],W.shape).ravel());vv.append(W.ravel())
 return csr_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(len(V)*3,n))
B=matrix(Q);use=np.flatnonzero(np.asarray(B.getnnz(1)).reshape(-1,3).any(1));assert not np.any(C[use]);W=np.ones(len(Q));W[changed]=2;W[np.unique(F[visible])]=5;W=np.repeat(np.sqrt(W),3);WB=B.multiply(W[:,None]).tocsr();rhs=(delta.ravel()*W)
def vel(V,c):
 return (matrix(V)@c).reshape(-1,3)
def flow(V,c,steps=6):
 y=V.copy();h=1/steps
 for _ in range(steps):
  a=vel(y,c);b=vel(y+h*a*.5,c);d=vel(y+h*b*.5,c);e=vel(y+h*d,c);y+=h*(a+2*b+2*d+e)/6
 return y
rows=[]
for reg in (.05,.20,.8):
 sol=lsqr(vstack([WB,eye(n,format='csr')*reg]),np.r_[rhs,np.zeros(n)],atol=1e-7,btol=1e-7,iter_lim=250)
 c=sol[0];print('LSQR',reg,sol[1],sol[2],sol[3],flush=True)
 for scale in (1.,.5,.25):
  V=flow(Q,c*scale,steps=4);P=(V*S).astype('<f4');assert np.array_equal(P[C],(Q*S).astype('<f4')[C]);v=P.astype(float)/S;e,a=metric(v);g=np.r_[e,a];bad=(g<.5)|(g>2);dv=np.maximum(low-g,0)+np.maximum(g-high,0);d=N(v-target);row={'reg':reg,'scale':scale,'shapeBad':int(bad.sum()),'newShapeBad':int((bad&~bad0).sum()),'worseExisting':int((dv>1e-5).sum()),'maxWorseRatio':float(dv.max(initial=0)),'visibleBad':int(((a[visible]<.5)|(a[visible]>2)).sum()),'visibleDeficit':float((np.maximum(.5-a[visible],0)+np.maximum(a[visible]-2,0)).sum()),'targetRmsMm':float(np.sqrt(np.mean(d[changed]**2))),'targetMaxMm':float(d[changed].max()),'maxMoveMm':float(N(v-Q).max()),'ownerExact':True,'sha':H(P.tobytes()),'coef':(c*scale).tolist()}
  print(tag,{k:v for k,v in row.items()if k!='coef'},flush=True);P.tofile(O/f'v60DeltMid-{tag}-{reg:g}-{scale:g}-135.f32');rows.append(row)
 (O/(tag+'.json')).write_text(json.dumps({'scope':__doc__,'spacingMm':spacing,'radiusMm':radius,'centersMm':center.tolist(),'radiiMm':rad.tolist(),'rows':rows,'releaseReady':False},indent=2))
