"""Minimal local L1 correction for transported neighboring pose.
Preserve true owner and previously frozen posterior support values exactly.
This is material-only planning, independent exact/bone/contact tests needed."""
from pathlib import Path
import numpy as np,json,sys,itertools,time,hashlib
from scipy.sparse import coo_matrix,csr_matrix,vstack,hstack,eye
from scipy.optimize import linprog
D=Path('../grid1400');G=Path('../grid0000');tag=sys.argv[1];z=np.load(D/(tag+'.npz'));Y=z['field'].copy();n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y)
owners=np.union1d(z['pinScapula'],z['pinHumerus']);fixed=np.union1d(owners,np.setdiff1d(z['posteriorFrozenNodes'],z['locallyReleasedPosteriorNodes']));ref=Y[fixed].copy()
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);ia,ib=tetra_edges(n)
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('base,_,_=evaluate(Y)')])
ts=time.time();start=Y.copy();initial,*_=evaluate(Y);best=Y.copy();bestKey=initial;hist=[];print('initial',initial,'fixed',len(fixed),flush=True)
for it in range(12):
 key,v,ex=evaluate(Y);bad=np.flatnonzero((ex>0).any(1))
 if not len(bad):break
 near=np.unique(np.r_[ia[bad].ravel(),ib[bad].ravel()]);mark=np.zeros(N,bool);mark[near]=True;ring=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));active=np.setdiff1d(np.unique(np.r_[ia[ring].ravel(),ib[ring].ravel()]),fixed)
 if it%3==2:
  mark[active]=True;ring=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));active=np.setdiff1d(np.unique(np.r_[ia[ring].ravel(),ib[ring].ravel()]),fixed)
 loc=np.full(N,-1,int);loc[active]=np.arange(len(active));m=loc>=0;affected=np.flatnonzero(m[ia].any(1)|m[ib].any(1));A=J(Y,ia[affected],ib[affected],h);vals,GJ=scalar(A,True);a=loc[ia[affected]];b=loc[ib[affected]]
 g=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((a[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((b[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9)
 ma=np.broadcast_to((a>=0)[:,None,:,None],(len(a),7,3,3)).reshape(-1,9);mb=np.broadcast_to((b>=0)[:,None,:,None],(len(b),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(affected)*7),9)
 nv=len(active)*3;AA=coo_matrix((np.r_[g[ma],-g[mb]],(np.r_[rv[ma.ravel()],rv[mb.ravel()]],np.r_[ca[ma],cb[mb]])),shape=(len(affected)*7,nv)).tocsr()
 rhs=(vals-lim).ravel();margin=np.where(rhs<0,2e-5,np.minimum(np.maximum(rhs,0)*.4,2e-5));rhs-=margin
 trust=.05 if it<6 else .12;keep=rhs<(np.asarray(abs(AA).sum(1)).ravel()*trust+1e-10);AA=AA[keep];rhs=rhs[keep]
 br=np.flatnonzero(rhs<0);slack=coo_matrix((-np.ones(len(br)),(br,np.arange(len(br)))),shape=(len(rhs),len(br))).tocsr();I=eye(nv,format='csr');O=csr_matrix((len(rhs),nv));O2=csr_matrix((nv,len(br)))
 mat=vstack([hstack([AA,O,slack]),hstack([I,-I,O2]),hstack([-I,-I,O2])],format='csr');obj=np.r_[np.zeros(nv),np.full(nv,.05),np.full(len(br),1000.)]
 ans=linprog(obj,A_ub=mat,b_ub=np.r_[rhs,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv+[(0,None)]*len(br),method='highs',options={'time_limit':35})
 if not ans.success:print('LP failed',ans.message,flush=True);break
 d=ans.x[:nv].reshape(-1,3);options=[]
 for q in [1.,.75,.5,.25]:
  U=Y.copy();U[active]+=q*d;k,*_=evaluate(U);options.append((k,U,q))
 k,U,scale=min(options,key=lambda x:(x[0][1],x[0][0]));record=dict(it=it,key=k,scale=scale,active=len(active),slack=float(ans.x[2*nv:].sum()),maxTotalShift=float(np.linalg.norm(U-start,axis=1).max()));hist.append(record);print(record,flush=True)
 if (k[0],k[1])<(bestKey[0],bestKey[1]):best=U.copy();bestKey=k
 if k[1]<key[1]:Y=U
 else:break
 assert np.array_equal(Y[fixed],ref)
 if time.time()-ts>250:break
out=tag+'-repair0000';assert np.array_equal(best[fixed],ref);d={k:z[k]for k in z.files};d['field']=best;np.savez_compressed(D/(out+'.npz'),**d);(G/(out+'.json')).write_text(json.dumps(dict(scope=__doc__,initial=initial,best=bestKey,history=hist,fixedNodes=len(fixed),ownerNodes=len(owners),ownerExact=True,maxCorrectionMm=float(np.linalg.norm(best-start,axis=1).max()),releaseReady=False),indent=2));print('DONE',bestKey,flush=True)
