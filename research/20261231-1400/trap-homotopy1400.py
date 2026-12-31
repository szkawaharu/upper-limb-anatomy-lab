"""High-angle upper trapezius strong-owner common ambient chart:
numerical continuation of unchanged trunk/clavicle pins to actual135
with entire ambient material/area/volume and monotone constraints.
Artificial continuation is solver scaffolding, not actual joint motion.
Feasible numerical result requires independent exact material, source
split, all-body contact and actual display checks. No attachment reassign."""
from pathlib import Path
import importlib.util,numpy as np,json,time,sys
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=load('tr','research/20261231-1400/trap-grid-screen1400.py');a=load('area','research/20261231-1000/component-grid-area1000.py');g=t.g;X=t.X;F=t.F;C=t.C;S=t.S;D=t.D;H=t.H
h=float(sys.argv[1]);phase=tuple(map(int,sys.argv[2]));iters=int(sys.argv[3]);step=float(sys.argv[4]);tag=f'traphom-h{h:g}-p{"".join(map(str,phase))}';ts=time.time();lo,n,node,j,w,pa,pb,over=t.grid(h,phase);assert not len(over);N=len(node);fixed=np.sort(np.r_[pa,pb]);free=np.setdiff1d(np.arange(N),fixed);ia,ib=g.tetra_edges(n);K=g.graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();M=len(ia);fac=splu((K[free][:,free]+diags(np.full(len(free),1e-7))).tocsc());B=K[free][:,fixed]
axis=t.rot.as_rotvec();a0=np.array(t.rig['rest'])/S;a1=np.array(t.rig['p'])/S
def pins(s):
 Q=node.copy();Q[pb]=Rotation.from_rotvec(axis*s).apply(node[pb]-a0)+a0+s*(a1-a0);return Q
def R(s):return Rotation.from_rotvec(axis*(s*.5)).as_matrix()
def met(Y,s):
 A=g.J(Y,ia,ib,h);q=a.met(A);J=R(s).T@A;v=np.linalg.eigvalsh((J+J.transpose(0,2,1))*.5)[:,0];sv=np.linalg.svd(A,compute_uv=False);det=np.linalg.det(A)
 b=np.maximum(.5-sv[:,2],0)**2+np.maximum(sv[:,0]-2,0)**2+np.maximum(.5-det,0)**2+np.maximum(det-2,0)**2+np.maximum(.5-sv[:,1]*sv[:,2],0)**2+np.maximum(sv[:,0]*sv[:,1]-2,0)**2
 return {**q,'monoMin':float(v.min()),'monoBad':int((v<.012).sum()),'materialSeverity':float(b.sum()),'monoSeverity':float(np.sum(np.maximum(.012-v,0)**2))}
def good(q):return not(q['badTets']or q['monoBad'])
def key(q):return(q['badTets']+q['monoBad']>0,q['materialSeverity']+q['monoSeverity'])
def hinge(x,L=.515,H=1.985):
 z=np.minimum(x-L,0)+np.maximum(x-H,0);return z*z,2*z
def pd(M):
 p0=M[:,0,0];p1=p0*M[:,1,1]-M[:,0,1]**2
 p2=M[:,0,0]*(M[:,1,1]*M[:,2,2]-M[:,1,2]**2)-M[:,0,1]*(M[:,0,1]*M[:,2,2]-M[:,0,2]*M[:,1,2])+M[:,0,2]*(M[:,0,1]*M[:,1,2]-M[:,0,2]*M[:,1,1])
 return (p0>1e-9)&(p1>1e-9)&(p2>1e-9)
def opt(prev,s0,s1):
 target=pins(s1);delta=target[fixed]-prev[fixed];seed=prev.copy();seed[fixed]=target[fixed];seed[free]+=fac.solve(-B@delta);rt=R(s1);base=met(seed,s1);best=seed.copy();bestq=base
 if good(base):return seed,base,0
 I=np.eye(3);L=.515;U0=1.985
 def unpack(x):
  q=target.copy();q[free]=x.reshape(-1,3);return q
 def obj(x):
  Y=unpack(x);A=g.J(Y,ia,ib,h);gr=A.transpose(0,2,1)@A;det=np.linalg.det(A);cs=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);cg=cs.transpose(0,2,1)@cs;ok=pd(gr-L*L*I)&pd(U0*U0*I-gr)&(det>L+1e-8)&(det<U0-1e-8)&pd(cg-L*L*I)&pd(U0*U0*I-cg)
  use=~ok;loss=0.;DG=np.zeros_like(A)
  if use.any():
   Z=A[use];u,s,v=np.linalg.svd(Z,full_matrices=False);dt=det[use];l,ds=hinge(s);loss+=l.sum();amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];l1,dl=hinge(amin);l2,dh=hinge(amax);loss+=(l1+l2).sum();ds[:,0]+=dh*s[:,1];ds[:,1]+=dh*s[:,0]+dl*s[:,2];ds[:,2]+=dl*s[:,1];ld,dd=hinge(dt);loss+=ld.sum();DG[use]=(u*ds[:,None,:])@v+dd[:,None,None]*cs[use]
  B0=rt.T@A;Z=(B0+B0.transpose(0,2,1))*.5;use=~pd(Z-.035*I)
  if use.any():
   e,v=np.linalg.eigh(Z[use]);err=np.minimum(e-.035,0);loss+=np.sum(err*err);DG[use]+=rt@((v*(2*err)[:,None,:])@v.transpose(0,2,1))
  edge=DG.transpose(0,2,1).reshape(-1,3)/h;G=np.stack([np.bincount(bb,weights=edge[:,k],minlength=N)-np.bincount(aa,weights=edge[:,k],minlength=N)for k in range(3)],1);d=Y-seed;Kz=K@d;reg=1e-7;loss+=reg*np.sum(d*Kz)/(h*h);G+=2*reg*Kz/(h*h)
  return float(loss),G[free].ravel()
 cnt=0
 class Stop(Exception):pass
 def cb(x):
  nonlocal cnt,best,bestq
  cnt+=1
  if cnt%5:return
  q=unpack(x);r=met(q,s1)
  if key(r)<key(bestq):best=q;bestq=r
  if good(r):best=q;bestq=r;raise Stop
 try:
  z=minimize(obj,seed[free].ravel(),jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':iters,'ftol':1e-13,'gtol':1e-7,'maxls':25,'maxcor':10});q=unpack(z.x);r=met(q,s1)
  if key(r)<key(bestq):best=q;bestq=r
 except Stop:pass
 return best,bestq,cnt
s0=0.;prev=node.copy();step0=step;hist=[]
while s0<1-1e-12:
 s1=min(1.,s0+step);Y,q,cnt=opt(prev,s0,s1);ok=good(q);hist.append({'parameter':s1,'ok':ok,'iterations':cnt,**q});print(tag,'t',round(s1,5),ok,q['badTets'],q['monoBad'],q['materialSeverity'],'seconds',round(time.time()-ts),flush=True)
 if ok:prev=Y;s0=s1;step=min(step0,step*1.5)
 else:
  step*=.5
  if step<1/256:break
 if time.time()-ts>330:break
result={'scope':__doc__,'angle':135,'h':h,'phase':phase,'sourceSHA':t.r['sourceRestSHA'],'facesSHA':t.r['facesSHA'],'ownerSHA':t.r['classesSHA'],'nodes':N,'ambientTets':M,'reached':s0,'history':hist,'seconds':time.time()-ts,'releaseReady':False}
if s0==1:
 V=np.einsum('ij,ijk->ik',w,prev[j]);pos=(V*S).astype('<f4');want=t.target;exact=np.array_equal(pos[C!=0],want[C!=0]);result['pinFloat32Exact']=bool(exact);result['fitRMSmm']=float(np.sqrt(np.mean(np.sum((V-t.Y)**2,axis=1))));assert exact
 f=D/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=prev,referenceRotation=R(1),position=pos,pinTrunk=pa,pinClavicle=pb);result.update({'fileSHA':H(f.read_bytes()),'fieldSHA':H(prev.tobytes()),'positionSHA':H(pos.tobytes())})
(D/(tag+'.json')).write_text(json.dumps(result,indent=2));print(tag,'DONE',s0,result['seconds'],flush=True)
