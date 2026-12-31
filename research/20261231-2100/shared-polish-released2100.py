"""Diagnostic local trust-region sequential linear material feasibility
from an exploratory shared field. Original middle owner and checked
posterior source nodes remain fixed exactly. Unaccepted diagnostic map
is never an adopted state. All unchanged endpoint gates remain required."""
from pathlib import Path
import sys,os,json,hashlib,time,itertools,numpy as np
from scipy.sparse import coo_matrix,hstack,eye
from scipy.optimize import linprog
D=Path('../grid1400');G=Path('../grid2100');H=lambda b:hashlib.sha256(b).hexdigest()
tag=sys.argv[1];z=np.load(D/(tag+'.npz'));Y=z['field'].copy();n=z['n'];h=float(z['step']);T=z['referenceRotation'];fixed=np.union1d(np.union1d(z['pinScapula'],z['pinHumerus']),np.setdiff1d(z['posteriorFrozenNodes'],z['locallyReleasedPosteriorNodes'] if 'locallyReleasedPosteriorNodes'in z.files else np.empty(0,int)));fixedRef=Y[fixed].copy();N=len(Y)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
ia,ib=tetra_edges(n);ts=time.time();history=[]
# All J bounds written as >= thresholds. Use analytic derivatives w.r.t.
# ambient J and exact sparse endpoint difference mapping.
def scalar(A,grad=False):
 if grad:u,sv,v=np.linalg.svd(A,full_matrices=False)
 else:sv=np.linalg.svd(A,compute_uv=False)
 det=np.linalg.det(A);M=T.T@A
 if grad:ev,W=np.linalg.eigh((M+M.transpose(0,2,1))*.5)
 else:ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)
 vv=np.column_stack([sv[:,2],-sv[:,0],det,-det,sv[:,1]*sv[:,2],-sv[:,0]*sv[:,1],ev[:,0]])
 if not grad:return vv
 g=[u[:,:,i,None]*v[:,i,None,:]for i in range(3)]
 # J column derivative of determinant.
 gd=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2)
 e=W[:,:,0];gm=(e@T.T)[:,:,None]*e[:,None,:]
 GG=np.stack([g[2],-g[0],gd,-gd,g[1]*sv[:,2,None,None]+g[2]*sv[:,1,None,None],-(g[0]*sv[:,1,None,None]+g[1]*sv[:,0,None,None]),gm],axis=1)
 return vv,GG
lim=np.array([.5,-2,.5,-2,.5,-2,.005]);margin=np.array([.00035,.00035,.00035,.00035,.00035,.00035,.0003])
def evaluate(Y):
 A=J(Y,ia,ib,h);v=scalar(A);ex=np.maximum(lim-v,0);return (int((ex>0).any(1).sum()),float(np.sum(ex*ex)),float(ex.max(initial=0))),v,ex
base,_,_=evaluate(Y);print('initial',base,'tets',len(ia),flush=True)
best=Y.copy();bestKey=base;trust=.08
for it in range(1,21):
 key,v,ex=evaluate(Y);bad=np.flatnonzero((ex>0).any(1));assert np.array_equal(Y[fixed],fixedRef)
 if not len(bad):break
 # Expand only around the current failed tets; all outside tets remain exact.
 # Global small-trust polish over remaining bad-tet vertices and
 # one ring. Constraints whose linear slack exceeds the full trust box
 # are removed conservatively; actual nonlinear gate independently tested.
 near=np.unique(np.r_[ia[bad].ravel(),ib[bad].ravel()]);mark=np.zeros(N,bool);mark[near]=True
 if it%3==0:
  ring=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));near=np.unique(np.r_[ia[ring].ravel(),ib[ring].ravel()])
 active=np.setdiff1d(near,fixed)
 if not len(active):break
 m=np.zeros(N,bool);m[active]=True;affected=np.flatnonzero(m[ia].any(1)|m[ib].any(1));A=J(Y,ia[affected],ib[affected],h);vals,GJ=scalar(A,True)
 # Include all inequalities on current affected tetrahedra. Allow
 # feasibility slack only where true gate currently fails, not valid rows.
 rr=np.repeat(np.arange(len(affected)*7),18)
 loc=np.full(N,-1,int);loc[active]=np.arange(len(active));a=loc[ia[affected]];b=loc[ib[affected]]
 # GJ [tet,constraint,outputAxis,inputAxis]. For each inputAxis edge,
 # output coordinates are the variable derivative.
 g=GJ.transpose(0,1,3,2).reshape(-1,9)/h
 colsA=(a[:,:,None]*3+np.arange(3)).reshape(-1,9);colsB=(b[:,:,None]*3+np.arange(3)).reshape(-1,9)
 ca=np.repeat(colsA[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat(colsB[:,None,:],7,axis=1).reshape(-1,9)
 liveA=np.repeat((a>=0)[:,None,:,None],7,axis=1);liveA=np.broadcast_to(liveA,(len(a),7,3,3)).reshape(-1,9)
 liveB=np.repeat((b>=0)[:,None,:,None],7,axis=1);liveB=np.broadcast_to(liveB,(len(b),7,3,3)).reshape(-1,9)
 # -gradient δ <= current value - required lower bound
 rv=np.repeat(np.arange(len(affected)*7),9)
 AA=coo_matrix((np.r_[g[liveA],-g[liveB]],(np.r_[rv[liveA.ravel()],rv[liveB.ravel()]],np.r_[ca[liveA],cb[liveB]])),shape=(len(affected)*7,len(active)*3)).tocsr()
 rhs=(vals-lim).ravel();# keep passing constraints close to the true bound, with margin where feasible
 req=np.tile(margin,len(affected));rhs-=req
 amp=np.asarray(abs(AA).sum(1)).ravel()*trust;keep=rhs<amp+1e-10
 AA=AA[keep];rhs=rhs[keep]
 br=np.flatnonzero(rhs<0);S=coo_matrix((-np.ones(len(br)),(br,np.arange(len(br)))),shape=(len(rhs),len(br))).tocsr()
 from scipy.sparse import vstack,csr_matrix
 nv=len(active)*3;ns=len(br);I=eye(nv,format='csr');Q=csr_matrix((nv,ns))
 M=vstack([hstack([AA,S,csr_matrix((len(rhs),nv))]),hstack([I,Q,-I]),hstack([-I,Q,-I])],format='csr')
 limrhs=np.r_[rhs,np.zeros(nv*2)]
 c=np.r_[np.zeros(nv),np.ones(ns),np.full(nv,.00025)];bound=[(-trust,trust)]*nv+[(0,None)]*ns+[(0,trust)]*nv
 r=linprog(c,A_ub=M,b_ub=limrhs,bounds=bound,method='highs-ipm',options={'time_limit':25})
 if not r.success:
  print('repair infeasible',it,r.message,flush=True);trust=max(.008,trust*.7)
  continue
 d=r.x[:len(active)*3].reshape(-1,3);accepted=None
 for a0 in [1.,.75,.5,.25,.125,.0625]:
  U=Y.copy();U[active]+=a0*d;q,*_=evaluate(U)
  # Prioritize total severity so worst defects can improve before count.
  if (q[1]<key[1]-1e-14 or q[0]<key[0]) and q[0]<=key[0]*1.1+5:
   if accepted is None or (q[1],q[0])<(accepted[0][1],accepted[0][0]):accepted=(q,U,a0)
 if accepted is None:
  trust=max(.008,trust*.7);print('no improving finite step',it,key,trust,flush=True)
 else:
  q,Y,al=accepted;trust=min(.25,trust*1.15);history.append(dict(iteration=it,key=q,alpha=al,trust=trust,active=len(active),affected=len(affected),lpSlack=float(r.fun)))
  if (q[0],q[1])<(bestKey[0],bestKey[1]):best=Y.copy();bestKey=q
  print('repair',it,q,'best',bestKey,'active',len(active),'affected',len(affected),'alpha',al,'seconds',round(time.time()-ts),flush=True)
 if time.time()-ts>300:break
out=tag+'-localpolish2100';assert np.array_equal(best[fixed],fixedRef);f=D/(out+'.npz');dct={k:z[k]for k in z.files};dct['field']=best;np.savez_compressed(f,**dct)
(G/(out+'.json')).write_text(json.dumps(dict(scope=__doc__,seed=tag,initial=base,best=bestKey,history=history,fieldSHA=H(best.tobytes()),fileSHA=H(f.read_bytes()),releaseReady=False),indent=2));print('DONE',bestKey,flush=True)
