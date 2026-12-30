"""Source-mesh as-rigid-as-possible surface relaxation with exact owner pins
and optional actual right shoulder contour targets. Not a volumetric material
model or an accepted collision-safe candidate."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.sparse import csr_matrix,coo_matrix,diags
from scipy.sparse.linalg import factorized
from scipy.spatial import cKDTree
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0700/results');S=.00555;N=lambda v:np.linalg.norm(v,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];angle=int(sys.argv[2]);k='v60DeltMid';X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4');pin=(w==0)|(w==1);root=R.parent if angle>=135 else Path('/tmp/stock-trap0330');Q0=np.fromfile(root/f'{k}-{angle}.f32','<f4').reshape(-1,3);Q=Q0.astype(float)/S
E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));n=len(X);i,j=E[:,0],E[:,1];rest=X[i]-X[j]
# Source-rest inverse length-squared gives short and long edges comparable
# influence, with a numerical floor only in the optimizer (not the gate).
ew=1/np.maximum(L,.35)**2
W=csr_matrix((np.r_[ew,ew],(np.r_[i,j],np.r_[j,i])),shape=(n,n));deg=np.asarray(W.sum(1)).ravel();Lmat=diags(deg)-W
free=np.flatnonzero(~pin);fixed=np.flatnonzero(pin);assert len(fixed)==220
# source target from previously measured actual right contour support.
ct=json.load(open('work0630/results/contour-target0630.json'));ids=np.array(list(map(int,ct['targetVertexWeights'])),int);right=np.array(ct['rightVector']);distance=cKDTree(X[ids]).query(X)[0];target0=np.fromfile('work0600/render-payload/v60DeltMid-135-stockfit0600.f32','<f4').reshape(-1,3).astype(float)/S
displacement=target0-Q if angle==135 else np.zeros_like(Q)
s=np.clip(distance/18,0,1);mask=1-s*s*(3-2*s);mask[pin]=0
# Near bone source anatomical guides are strong original stock regularization
# in this diagnostic. Exact independent bone and muscle checks follow.
anchor=json.load(open('work0600/results/deltoid-anchors0600.json'));guide=np.union1d(anchor['nearA3mmWeightBelow025'],anchor['nearB3mmWeightAbove05'])
boost=np.ones(n);boost[guide]=5;boost[pin]=20
vis=np.array(json.load(open('work0600/results/deltoid-stock-and-raw0600.json'))['visibleBadSourceIDs'],int)
def geom(V):
 e=N(V[i]-V[j])/L;a=N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/A
 return e,a
e0,a0=geom(Q);lo=np.r_[np.minimum(.5,e0),np.minimum(.5,a0)];hi=np.r_[np.maximum(2,e0),np.maximum(2,a0)];old=np.r_[((e0<.5)|(e0>2)),((a0<.5)|(a0>2))]
def assess(Y):
 P=(Y*S).astype('<f4');P[pin]=Q0[pin];v=P.astype(float)/S;e,a=geom(v);g=np.r_[e,a];bad=(g<.5)|(g>2);loss=np.maximum(.5-g,0)+np.maximum(g-2,0);d=N(v-Q);dev=np.maximum(lo-g,0)+np.maximum(g-hi,0)
 return {'shapeBad':int(bad.sum()),'edgeBad':int(bad[:len(E)].sum()),'areaBad':int(bad[len(E):].sum()),'newShapeBad':int((bad&~old).sum()),'worseRatioCount':int((dev>1e-5).sum()),'shapeLoss':float(loss.sum()),'visibleBad':int(((a[vis]<.5)|(a[vis]>2)).sum()),'visibleLoss':float((np.maximum(.5-a[vis],0)+np.maximum(a[vis]-2,0)).sum()),'maxMoveMm':float(d.max()),'meanMoveMm':float(d.mean()),'rightMeanBoundaryMoveMm':float(np.mean((v[ids]-Q[ids])@right)),'sha':H(P.tobytes()),'ownerBytesExact':True},P
# Compute optimal local rotations using weighted covariance; surface one-ring
# data does not certify true material volume.
def rotations(V):
 v=V[i]-V[j];vouter=ew[:,None,None]*v[:,:,None]*rest[:,None,:];cov=np.zeros((n,3,3))
 np.add.at(cov,i,vouter);np.add.at(cov,j,vouter);U,s,Vh=np.linalg.svd(cov);sg=np.linalg.det(U@Vh);U[:,:,2]*=sg[:,None];return U@Vh
def rhs(R):
 v=ew[:,None]*np.einsum('nij,nj->ni',(R[i]+R[j])*.5,rest);b=np.zeros((n,3));np.add.at(b,i,v);np.add.at(b,j,-v);return b
params=[(.025,0),(.08,0),(.25,0),(.08,.25),(.08,.5),(.08,.8),(.025,.5),(.25,.5),(.08,1.)] if mode=='stock' else [(.08,0),(.025,0),(.25,0),(.08,.5),(.025,.5)]
out=[]
for lam,alpha in params:
 Y=Q.copy() if mode=='stock' else target0.copy()
 T=Q+alpha*mask[:,None]*displacement;T[pin]=Q[pin];p=lam*np.maximum(deg,.01)*boost;M=Lmat+diags(p);sol=factorized(M[free][:,free].tocsc());B=M[free][:,fixed]@Q[fixed];hist=[]
 for it in range(16):
  rot=rotations(Y);b=rhs(rot)+p[:,None]*T;Y[free]=np.stack([sol((b[free]-B)[:,k0])for k0 in range(3)],1);Y[pin]=Q[pin];Y[deg==0]=Q[deg==0]
  if it in (0,3,7,15):
   row,P=assess(Y);hist.append({'iteration':it,**row})
 tag=f'arap-{mode}-{lam:g}-{alpha:g}';row,P=assess(Y);P.tofile(O/f'{k}-{tag}-{angle}.f32');out.append({'tag':tag,'lambda':lam,'targetBlend':alpha,'history':hist,**row});print(tag,row,flush=True)
 (O/f'arap-{mode}-{angle}0700.json').write_text(json.dumps({'scope':__doc__,'angle':angle,'mode':mode,'rows':out,'releaseReady':False},indent=2))
