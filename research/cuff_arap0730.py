"""Constrained source-topology surface ARAP in research only. Exact source-only near-bone proxies, no attachment motion. Shape/bone diagnostic, not local volume certification."""
from pathlib import Path as P
import numpy as np, json,hashlib
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
helper=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
R=json.load(open(A/'receipt.json'));norm=lambda a:np.linalg.norm(a,axis=-1)
name='teresMinor';z=np.load(D/f'{name}-source.npz');V=z['source'];F=z['faces'];w=np.load(D/f'{name}-bindings.npz');pin=w['origin']|w['insertion'];free=np.flatnonzero(~pin);pins=np.flatnonzero(pin)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
I=np.r_[E[:,0],E[:,1]];J=np.r_[E[:,1],E[:,0]]
dV=V[I]-V[J];length=norm(dV)
# Positive bounded inverse-length weights. Exact symmetry. 
ww=1/np.maximum(length,.15);L0=coo_matrix((ww,(I,J)),shape=(len(V),len(V))).tocsr();diag=np.asarray(L0.sum(1)).ravel();L=diags(diag)-L0
refArea=norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/2
refEdge=norm(V[E[:,0]]-V[E[:,1]])
def stats(X):
 ar=norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))/2/np.maximum(refArea,1e-20)
 ed=norm(X[E[:,0]]-X[E[:,1]])/np.maximum(refEdge,1e-20)
 def vol(X):
  t=X[F];return np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6
 return {'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeBad':int(((ed<.5)|(ed>2)).sum()),'volumeRatio':float(vol(X)/vol(V)),'areaMax':float(ar.max()),'areaMin':float(ar.min())}
def rotations(Y):
 dv=Y[I]-Y[J];h=np.zeros((len(V),3,3));tt=ww[:,None,None]*dv[:,:,None]*dV[:,None,:];np.add.at(h,I,tt)
 U,S,VT=np.linalg.svd(h);r=U@VT;neg=np.linalg.det(r)<0;U[neg,:,2]*=-1;r=U@VT;return r
def energy(Y,R,T,lam):
 d=Y[I]-Y[J]-.5*np.einsum('nij,nj->ni',R[I]+R[J],dV);return (ww*norm(d)**2).sum()+lam*(diag[free]*norm(Y[free]-T[free])**2).sum()
rows=[]
for e in[0,45,90,101]:
 fr=next(x for x in R['frames']if x['elev']==e);B={k:Bone(fn,fr['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
 orig={k:np.maximum(-b.signed(V,False),0)for k,b in B.items()}
 base=np.fromfile(D/f'{e}-{name}-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s
 b=stats(base)
 for lam in [.01,.05,.25,1.]:
  X=base.copy()
  K=L+diags(lam*diag);solve=splu(K[free][:,free].tocsc());fixed=K[free][:,pins]@base[pins]
  for step in range(40):
   r=rotations(X);t=ww[:,None]*.5*np.einsum('nij,nj->ni',r[I]+r[J],dV);rhs=np.zeros_like(V);np.add.at(rhs,I,t)
   q=X.copy();q[free]=solve.solve(rhs[free]+lam*diag[free,None]*base[free]-fixed)
   shift=norm(q-X).max();X=q
   if shift<1e-3:break
  assert np.array_equal(X[pins],base[pins])
  a=stats(X);row={'elev':e,'lambda':lam,'steps':step+1,'lastShiftMm':float(shift),'base':b,'candidate':a,'fixedCount':len(pins),'bone':{}}
  for k,bo in B.items():
   old=np.maximum(-bo.signed(base),0)-orig[k];new=np.maximum(-bo.signed(X),0)-orig[k]
   row['bone'][k]={'oldDepth':float(old.max()),'newDepth':float(new.max()),'newOver01':int(((old<=.1)&(new>.1)).sum()),'worse':int((new>np.maximum(old,.1)+1e-6).sum())}
  P0=(X*s).astype('<f4');p=D/f'{e}-{name}-arap-{lam}.f32';P0.tofile(p);row['sha256']=hashlib.sha256(p.read_bytes()).hexdigest();rows.append(row);print(json.dumps(row),flush=True);(D/'arap-audit.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
