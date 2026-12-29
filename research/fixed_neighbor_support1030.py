"""Provisional one-sided active contact supports against exact existing stock muscle surfaces.
The fixed obstacle interpolates its exact supplied source and posed arrays only during a
static numerical solve; not a physical joint path and not a clinical model.
Original source-rest intersecting/unresolved pairs are always separately recorded, not accepted.
"""
import numpy as np,json
from scipy.spatial import cKDTree
def norm(x):return np.linalg.norm(x,axis=-1)
def frame(T):
 x=T[:,1]-T[:,0];x/=np.maximum(norm(x)[:,None],1e-24);z=np.cross(x,T[:,2]-T[:,0]);z/=np.maximum(norm(z)[:,None],1e-24);y=np.cross(z,x);return np.stack((x,y,z),axis=2)
def axes_all(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);cr=np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3);ax=np.concatenate([na[:,None],nb[:,None],cr],1);ln=norm(ax);ax/=np.maximum(ln[:,:,None],1e-30)
 pa=np.einsum('nvi,nki->nkv',A,ax);pb=np.einsum('nvi,nki->nkv',B,ax);ga=pa.min(2)-pb.max(2);gb=pb.min(2)-pa.max(2);d=np.maximum(ga,gb);d[ln<1e-10]=-np.inf;ax*=np.where(ga>=gb,1.,-1.)[:,:,None];return d,ax
def near_pairs(A,B,sat,margin=.30):
 ac=A.mean(1);ar=np.max(norm(A-ac[:,None]),axis=1);bc=B.mean(1);br=np.max(norm(B-bc[:,None]),axis=1);tree=cKDTree(bc);hits=[]
 for st in range(0,len(A),400):
  aa=ac[st:st+400];rr=ar[st:st+400];ls=tree.query_ball_point(aa,rr+br.max()+margin);ii=np.repeat(np.arange(st,st+len(aa)),[len(x)for x in ls]);jj=np.concatenate([np.asarray(i,int)for i in ls])
  ok=norm(ac[ii]-bc[jj])<=ar[ii]+br[jj]+margin;ii=ii[ok];jj=jj[ok];aa=A[ii];bb=B[jj];ok=((aa.min(1)<=bb.max(1)+margin)&(bb.min(1)<=aa.max(1)+margin)).all(1);ii=ii[ok];jj=jj[ok]
  for j0 in range(0,len(ii),4000):
   i=ii[j0:j0+4000];j=jj[j0:j0+4000];gap,_=sat(A[i],B[j]);k=gap<=margin;hits.extend(zip(i[k].tolist(),j[k].tolist()))
 return set(hits)
class FixedSurfaceSupport:
 def __init__(self,d,B0,B1,G,name,pair,sat):
  self.d=d;self.name=d['name']+'/'+name;self.B0=B0;self.B1=B1;self.G=G;self.oracle=pair;self.sat=sat
  self.r,self.ru,_=pair(d['V'][d['F']],B0[G]);self.dqs,self.dqsu,_=pair(d['Y'][d['F']],B1[G])
  def area(T):return norm(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]))/2.
  self.aa=area(d['V'][d['F']]);self.bb=area(B0[G]);self.planes={};self.lam={};self.active=None
 def pose(self,a):return (1-a)*self.B0+a*self.B1
 def refresh(self,X,a,margin=.30):
  V=self.d['V'];F=self.d['F'];A=X[self.d['vid']];B=self.pose(a);near=near_pairs(A[F],B[self.G],self.sat,margin);U=sorted(near-self.r-self.ru)
  new={};newLam={};pinInfeasible=[];unknown=[];planeAudit={'newAxisChosen':0,'oldInfeasibleNewFeasible':0,'falseConstraintAvoided':0,'oldFeasible':0,'newFeasible':0,'oldMaxViolation':0.,'newMaxViolation':0.}
  for st in range(0,len(U),2500):
   u=U[st:st+2500];ix=np.asarray(u,int);i=ix[:,0];j=ix[:,1];A0=V[F[i]];B0=self.B0[self.G[j]];A1=A[F[i]];B1=B[self.G[j]]
   d,n=axes_all(A0,B0);ra=frame(A1)@np.transpose(frame(A0),(0,2,1));rb=frame(B1)@np.transpose(frame(B0),(0,2,1))
   ns=np.concatenate([np.einsum('nij,nkj->nki',ra,n),np.einsum('nij,nkj->nki',rb,n),n],axis=1);valid=np.tile(d>1e-7,(1,3))&(norm(ns)>.999)
   # Add exact CURRENT SAT axes only when the original source triangles are
   # also strictly separated along that axis, and choose the original side.
   # This is a broader valid support search, not a lowered gap or pin threshold.
   _,cur=axes_all(A1,B1)
   ar=np.einsum('nvi,nki->nkv',A0,cur);br=np.einsum('nvi,nki->nkv',B0,cur)
   gpos=ar.min(2)-br.max(2);gneg=br.min(2)-ar.max(2)
   cur=cur*np.where(gpos>=gneg,1.,-1.)[:,:,None]
   cv=(np.maximum(gpos,gneg)>1e-7)&(norm(cur)>.999)
   oldN=ns.shape[1];ns=np.concatenate([ns,cur],axis=1);valid=np.concatenate([valid,cv],axis=1)
   ag=np.einsum('nvi,nki->nkv',A1,ns);bg=np.einsum('nvi,nki->nkv',B1,ns);bmax=bg.max(2);gap=ag.min(2)-bmax;pin=self.d['pin'][F[i]];amin=np.where(pin[:,None,:],ag,np.inf).min(2)
   ok=valid&(amin>=bmax+.0005);gap[~ok]=-np.inf;choice=gap.argmax(1)
   oldg=gap[:,:oldN].max(1);bestg=gap.max(1);oldok=np.isfinite(oldg);newok=np.isfinite(bestg)
   planeAudit['oldFeasible']+=int(oldok.sum());planeAudit['newFeasible']+=int(newok.sum())
   planeAudit['oldInfeasibleNewFeasible']+=int((~oldok&newok).sum())
   planeAudit['falseConstraintAvoided']+=int((oldok&(oldg<.0005)&(bestg>=.0005)).sum())
   planeAudit['newAxisChosen']+=int(((gap.argmax(1)>=oldN)&newok).sum())
   if oldok.any():planeAudit['oldMaxViolation']=max(planeAudit['oldMaxViolation'],float(np.maximum(.0005-oldg[oldok],0).max()))
   if newok.any():planeAudit['newMaxViolation']=max(planeAudit['newMaxViolation'],float(np.maximum(.0005-bestg[newok],0).max()))

   for z,key in enumerate(u):
    if not valid[z].any():unknown.append(key);continue
    if not ok[z].any():pinInfeasible.append(key);continue
    nn=ns[z,choice[z]];new[key]=nn;newLam[key]=self.lam.get(key,np.zeros((3,3)))if key in self.planes and nn@self.planes[key]>.90 else np.zeros((3,3))
  print('EXTENDED_SUPPORT',self.name,json.dumps(planeAudit),flush=True);self.planeAudit=planeAudit
  self.planes=new;self.lam=newLam;self.active=None;keys=sorted(new)
  if keys:
   ij=np.asarray(keys,int);i,j=ij.T;nn=np.stack([new[k]for k in keys]);Aids=self.d['vid'][F[i]];Bpos=B[self.G[j]]
   ca=np.bincount(i,minlength=len(F));cb=np.bincount(j,minlength=len(self.G));w=np.maximum(np.minimum(self.aa[i]/np.maximum(ca[i],1),self.bb[j]/np.maximum(cb[j],1)),1e-4)
   lm=np.asarray([newLam[k]for k in keys]);self.active=(Aids,Bpos,nn,w,lm,keys)
  h,u,_=self.oracle(A[F],B[self.G])
  return {'name':self.name,'nearPairs':len(near),'selectedPlanes':len(new),'unknownRestPlane':len(unknown),'pinInfeasible':len(pinInfeasible),'restPairs':len(self.r),'DqsPairs':len(self.dqs),'actualPairs':len(h),'newVsRest':len(h-self.r),'newVsDqs':len(h-self.dqs),'unresolved':len(u),'unresolvedNewVsRest':len(u-self.ru),'newRestIntersectionsWithoutPlane':len((h-self.r)-set(new))}
 def energy_grad(self,X,g,kc):
  if self.active is None:return 0.
  ids,B,n,w,lm,keys=self.active;pa=np.einsum('nvi,ni->nv',X[ids],n);pb=np.einsum('nvi,ni->nv',B,n);gap=pb[:,None,:]-pa[:,:,None]+.0005
  zz=np.maximum(lm+kc*gap,0.);val=float(np.sum(w[:,None,None]*(zz*zz-lm*lm)/(2*kc)));fa=-(w[:,None]*zz.sum(2))[:,:,None]*n[:,None,:];np.add.at(g,ids.ravel(),fa.reshape(-1,3));return val
 def update_lambda(self,X,kc):
  if self.active is None:return {'maxViolation':0.,'positivePairs':0}
  ids,B,n,w,lm,keys=self.active;pa=np.einsum('nvi,ni->nv',X[ids],n);pb=np.einsum('nvi,ni->nv',B,n);gap=pb[:,None,:]-pa[:,:,None]+.0005;z=np.maximum(lm+kc*gap,0.);self.lam=dict(zip(keys,z))
  return {'maxViolation':float(np.maximum(gap,0).max()),'positivePairs':int((gap.max((1,2))>1e-7).sum()),'maxLambda':float(z.max())}
