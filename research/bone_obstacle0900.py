"""Static numerical homotopy bone obstacle support planes, derived from exact source bone geometry.
No anatomical attachment changes, no clinical or continuous joint-motion guarantee.
All original vertex/edge-midpoint/face-centroid samples retained and independent signed-distance
verification required; linearized planes are temporary optimizer constraints, not proof.
"""
import numpy as np
from scipy.spatial.transform import Rotation,Slerp
def norm(x):return np.linalg.norm(x,axis=-1)
class BoneObstacle:
 def __init__(self,d,bone,rig,name):
  self.d=d;self.bone=bone;self.rig=rig;self.name=d['name']+'/'+name
  V=d['V'];F=d['F'];edge=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
  self.ids=np.concatenate([np.repeat(np.arange(len(V))[:,None],3,axis=1),np.c_[edge,edge[:,1]],F])
  self.bary=np.concatenate([np.tile([1.,0.,0.],(len(V),1)),np.tile([.5,.5,0.],(len(edge),1)),np.tile([1/3]*3,(len(F),1))])
  self.gids=d['vid'][self.ids]
  self.fixed=((d['pin'][self.ids])|(self.bary==0)).all(1)
  area=norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/2
  vw=np.zeros(len(V));np.add.at(vw,F.ravel(),np.repeat(area/3,3))
  self.w=np.maximum(np.r_[vw/3,(vw[edge[:,0]]+vw[edge[:,1]])/12,area/3],1e-5)
  Q=np.einsum('nvi,nv->ni',V[self.ids],self.bary);self.restSigned=bone.signed(Q,False,margin=.5);self.target=np.minimum(self.restSigned,0.)
  self.lam={};self.normals={};self.active=None;self.last=None
 def pose(self,a):
  self.bone.rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],self.rig['q']]))([a])[0]
  self.bone.rest=np.asarray(self.rig['rest'])/.00555;pos=np.asarray(self.rig['p'])/.00555;self.bone.p=self.bone.rest+a*(pos-self.bone.rest)
 def sample(self,X):return np.einsum('nvi,nv->ni',X[self.gids],self.bary)
 def refresh(self,X,a,margin=.5):
  self.pose(a);Q=self.sample(X);sd=self.bone.signed(Q,True,margin=margin);violation=self.target-sd
  sel=np.flatnonzero((sd<self.target+margin)&~self.fixed)
  gradients=self.bone.grad(Q[sel]);length=norm(gradients);valid=np.isfinite(gradients).all(1)&(length>.999-1e-4)&(length<1.001+1e-4)
  invalid=sel[~valid];sel=sel[valid];gradients=gradients[valid]/length[valid,None]
  bias=self.target[sel]-sd[sel]+np.einsum('ni,ni->n',gradients,Q[sel])
  lm=np.asarray([self.lam.get(int(i),0.)if int(i)in self.normals and self.normals[int(i)]@n>.9 else 0. for i,n in zip(sel,gradients)])
  self.normals={int(i):n for i,n in zip(sel,gradients)};self.lam={int(i):float(l)for i,l in zip(sel,lm)}
  self.active=(self.gids[sel],self.bary[sel],gradients,bias,self.w[sel],lm,sel) if len(sel)else None
  self.last={'name':self.name,'samples':len(sd),'fixedSamples':int(self.fixed.sum()),'active':len(sel),'unresolvedGradient':len(invalid),'newDepthOver.1':int((violation>.1).sum()),'fullyFixedOver.1':int(((violation>.1)&self.fixed).sum()),'freePartOver.1':int(((violation>.1)&~self.fixed).sum()),'maxAdditionalMm':float(max(0,violation.max())),'fullyFixedMaxMm':float(max(0,violation[self.fixed].max())) if self.fixed.any()else 0.}
  return self.last
 def measure(self,X,a):
  self.pose(a);Q=self.sample(X);sd=self.bone.signed(Q,True,margin=.5);v=self.target-sd
  return {'name':self.name,'newDepthOver.1':int((v>.1).sum()),'fullyFixedOver.1':int(((v>.1)&self.fixed).sum()),'maxAdditionalMm':float(max(0,v.max()))}
 def energy_grad(self,X,g,kc):
  if self.active is None:return 0.
  ids,b,nn,bias,w,lm,sel=self.active;Q=np.einsum('nvi,nv->ni',X[ids],b);gap=bias-np.einsum('ni,ni->n',nn,Q)
  zz=np.maximum(lm+kc*gap,0.);val=float(np.sum(w*(zz*zz-lm*lm)/(2*kc)))
  force=-(w*zz)[:,None]*nn;np.add.at(g,ids.ravel(),(force[:,None,:]*b[:,:,None]).reshape(-1,3));return val
 def update_lambda(self,X,kc):
  if self.active is None:return {'maxPlaneViolation':0.,'violatingPlanes':0}
  ids,b,nn,bias,w,lm,sel=self.active;Q=np.einsum('nvi,nv->ni',X[ids],b);gap=bias-np.einsum('ni,ni->n',nn,Q);zz=np.maximum(lm+kc*gap,0.);self.lam={int(i):float(l)for i,l in zip(sel,zz)}
  return {'maxPlaneViolation':float(np.maximum(gap,0).max()),'violatingPlanes':int((gap>1e-7).sum()),'maxLambda':float(zz.max())}
