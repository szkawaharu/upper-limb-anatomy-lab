"""Independent consensus ADMM feasibility test on a common source chart at
measured 90°. Global injectivity via strong monotonicity and separate
original local material/area projections. ADMM heuristic failure is not
an infeasibility proof. Original true pins exact; guarded released source
points soft-near original rigid scapular targets and final actual guard.
"""
from pathlib import Path
from types import SimpleNamespace
import importlib.util,numpy as np,json,sys,time,os
from scipy.sparse import diags,coo_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial.transform import Rotation
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat','research/20261231-1000/component-material1000.py');g=mat.g;p=mat.p;origgrp=g.grp.copy();g.grp=np.zeros_like(g.grp)
mode=sys.argv[1];h=float(sys.argv[2]);phase=tuple(map(int,sys.argv[3]));iters=int(sys.argv[4]);frac=float(sys.argv[5]);mw=float(sys.argv[6]);swgt=float(sys.argv[7]);tag=f'common-admm-{mode}-h{h:g}-p{"".join(map(str,phase))}-r{frac:g}-w{mw:g}-s{swgt:g}';O=Path('../grid1200');start=time.time()
lo,n,node,ix,pin,po,support,V,d,info=p.constraint(0,mode,h,phase,90);assert info['targetResidualMm']<5e-8 and len(ix)==len(g.X)
occ,bound,proof=mat.o.occupancy(g.X0,g.F,lo,n,h);ia,ib=g.tetra_edges(n);active=np.tile(occ.ravel(),6);surf=np.tile(bound.ravel(),6)[active];ii,jj=ia[active],ib[active];a,b=ia.ravel(),ib.ravel();c,e=ii.ravel(),jj.ravel();N=len(node)
Kall=g.graph(ia,ib,N);Kmat=g.graph(ii,jj,N);mu=1e-6
released=g.ids[g.owners==1] if mode=='slide'else np.empty(0,int);releasedTarget=g.transform(g.X[released],1,g.rigs[90]) if len(released) else np.empty((0,3))
if len(released):
 j,w=g.weights(g.X[released],lo,n,h);J=coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr();Kslide=J.T@J;rhsSlide=swgt*J.T@releasedTarget
else:Kslide=diags(np.zeros(N));rhsSlide=np.zeros((N,3))
fac=splu(Kall+mw*Kmat+swgt*Kslide+diags(np.full(N,mu)));Ct=np.zeros((N,len(V)));Ct[support]=V.T;P0=fac.solve(Ct);S=V@P0[support];sf=cho_factor((S+S.T)*.5)
def solve(rhs,target):
 z=fac.solve(rhs);z+=P0@cho_solve(sf,target-V@z[support]);return z
Xpin=g.X[pin];Ypin=Xpin.copy()
for k in [1,2]:Ypin[po==k]=g.transform(Xpin[po==k],k,g.rigs[90])
x0=Xpin.mean(0);y0=Ypin.mean(0);u,s0,v=np.linalg.svd((Xpin-x0).T@(Ypin-y0));T=v.T@u.T
if np.linalg.det(T)<0:v[-1]*=-1;T=v.T@u.T
ref=(node-x0)@T.T+y0
Rot=Rotation.from_rotvec(Rotation.from_quat(g.rigs[90]['humerus']['q']).as_rotvec()*frac).as_matrix()
def mono(A):
 Z=Rot.T@A;S=.5*(Z+Z.transpose(0,2,1));K=Z-S;e,U=np.linalg.eigh(S);S1=(U*np.maximum(e,.035)[:,None,:])@U.transpose(0,2,1);return Rot@(K+S1)
def monoMetric(A):
 Z=Rot.T@A;return np.linalg.eigvalsh(.5*(Z+Z.transpose(0,2,1)))[:,0]
def met(Y):
 A=g.J(Y,ia,ib,h);q=mat.metrics(A[active],surf);z=monoMetric(A)
 return {**q,'monotoneMin':float(z.min()),'monotoneBadTets':int((z<.012).sum()),'monoSeverity':float(np.sum(np.maximum(.012-z,0)**2)),'releasedRMSmm':float(np.sqrt(np.mean(np.sum((J@Y-releasedTarget)**2,1))))if len(released)else 0.}
def key(q):return(q['negativeDetTets'],q['monotoneBadTets']>0 or q['badTets']>0,q['sumViolationSquared']+q['monoSeverity'],q['releasedRMSmm'])
def gate(q):return not(q['badTets']or q['monotoneBadTets'])
def scatter(target,a,b):return np.stack([np.bincount(b,weights=target[:,k],minlength=N)-np.bincount(a,weights=target[:,k],minlength=N)for k in range(3)],1)
Y=solve((Kall+mw*Kmat)@ref+rhsSlide+mu*ref,d);U=np.zeros((len(ia),3,3));Z=np.zeros((len(ii),3,3));best=Y.copy();bestq=met(Y);hist=[{'iteration':0,**bestq}]
for it in range(1,iters+1):
 A=g.J(Y,ia,ib,h);B=A[active];C1=mono(A+U);C2=np.empty_like(B);C2[surf]=mat.area.proj((B+Z)[surf]);C2[~surf]=g.project((B+Z)[~surf])
 R1=(C1-U).transpose(0,2,1).reshape(-1,3)*h;R2=(C2-Z).transpose(0,2,1).reshape(-1,3)*h
 Y=solve(scatter(R1,a,b)+mw*scatter(R2,c,e)+rhsSlide+mu*ref,d)
 A=g.J(Y,ia,ib,h);U+=A-C1;Z+=A[active]-C2
 if it%10==0:
  q=met(Y);hist.append({'iteration':it,'monoResidual':float(np.sqrt(np.mean((A-C1)**2))),'materialResidual':float(np.sqrt(np.mean((A[active]-C2)**2))),**q})
  if key(q)<key(bestq):best=Y.copy();bestq=q
  if it%50==0 or gate(q):print(tag,'it',it,'bad',q['badTets'],'mono',q['monotoneBadTets'],'minMono',round(q['monotoneMin'],4),'slide',round(q['releasedRMSmm'],3),'sec',round(time.time()-start,1),flush=True)
  if gate(q)and(mode=='fixed'or q['releasedRMSmm']<.08):best=Y.copy();bestq=q;break
 if time.time()-start>460:print('time cap',flush=True);break
q={'scope':__doc__,'mode':mode,'h':h,'phase':phase,'refFrac':frac,'materialWeight':mw,'slideWeight':swgt,'pinConstraint':info,'occupancy':proof,'ambientTets':len(ia),'materialTets':int(active.sum()),'best':bestq,'history':hist,'seconds':time.time()-start,'releaseReady':False}
if gate(bestq):
 j,w=g.weights(g.X,lo,n,h);pos=(np.einsum('ij,ijk->ik',w,best[j])*g.S).astype('<f4');assert np.array_equal(pos[pin],(Ypin*g.S).astype('<f4'))
 f=O/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=best,sourceIndices=ix,position=pos,retained=occ,boundary=bound,referenceRotation=Rot);q['fieldSHA']=g.H(best.tobytes());q['fileSHA']=g.H(f.read_bytes());q['positionSHA']=g.H(pos.tobytes())
 if mode=='slide':
  gp=SimpleNamespace(**{k:getattr(g,k)for k in ['X','ids','owners','H','S','weights','transform','rigs']},grp=origgrp);sg=load('sg','research/20261231-1030/sliding-coupled-patch1030.py');os.environ['SLIDE_RESERVE_TIGHTEN']='.005';checks=[]
  for c in [7,8]:
   guard=sg.Guard(SimpleNamespace(g=gp,h=h,mode='slide'),c,SimpleNamespace(lo=lo,n=n),20 if c==7 else 40);r=guard.measure(best);checks.append({'group':c,**r})
  q['guardedProximity']=checks;q['guardedProximityPass']=all(not(x['patchGapCount']or x['signedDepthCount'])for x in checks)
(O/(tag+'.json')).write_text(json.dumps(q,indent=2));print(tag,'DONE',bestq['badTets'],bestq['monotoneBadTets'],q['seconds'],flush=True)
