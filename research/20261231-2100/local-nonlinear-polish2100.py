"""Independent small final material/monotonicity repair of diagnostic
common chart using nonlinear SLSQP; exact true owners and all nonlocal
prior posterior support fixed. No geometry acceptance without rational
and whole-body verification."""
from pathlib import Path
import numpy as np,json,sys,itertools,time,hashlib
from scipy.optimize import minimize
D=Path('../grid1400');G=Path('../grid2100');tag=sys.argv[1];z=np.load(D/(tag+'.npz'));Y=z['field'].copy();n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y);fixed=np.union1d(np.union1d(z['pinHumerus'],z['pinScapula']),np.setdiff1d(z['posteriorFrozenNodes'],z.get('locallyReleasedPosteriorNodes',np.empty(0,int))));ref=Y[fixed].copy()
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);ia,ib=tetra_edges(n)
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('base,_,_=evaluate(Y)')])
ts=time.time();initial,*_=evaluate(Y);best=Y.copy();bestKey=initial;hist=[];print('initial',initial,flush=True)
for it in range(8):
 key,v,ex=evaluate(Y);bad=np.flatnonzero((ex>0).any(1))
 if not len(bad):break
 near=np.unique(np.r_[ia[bad].ravel(),ib[bad].ravel()]);mark=np.zeros(N,bool);mark[near]=True;ring=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));active=np.setdiff1d(np.unique(np.r_[ia[ring].ravel(),ib[ring].ravel()]),fixed)
 if it%2==1:
  mark[active]=True;ring=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));active=np.setdiff1d(np.unique(np.r_[ia[ring].ravel(),ib[ring].ravel()]),fixed)
 m=np.zeros(N,bool);m[active]=True;affected=np.flatnonzero(m[ia].any(1)|m[ib].any(1));A=J(Y,ia[affected],ib[affected],h);v0,gg=scalar(A,True);rhs=(v0-lim);loc=np.full(N,-1,int);loc[active]=np.arange(len(active));aa=loc[ia[affected]];bb=loc[ib[affected]]
 # Evaluate full set of affected constraints; only far above bound are
 # screened using initial slack. Every final global gate is recomputed.
 trust=.04 if it<3 else .12;sel=rhs<.15;rows=np.flatnonzero(sel.ravel());target=np.tile(lim,(len(affected),1));target+=np.where(rhs<0,2e-5,np.minimum(np.maximum(rhs,0)*.3,2e-5));target=target.ravel()[rows]
 last=[None,None,None]
 def calc(q):
  if last[0] is not None and np.array_equal(last[0],q):return last[1:]
  Z=Y.copy();Z[active]+=q.reshape(-1,3);B=J(Z,ia[affected],ib[affected],h);v,GG=scalar(B,True);out=v.ravel()[rows]-target;g=GG.transpose(0,1,3,2).reshape(-1,9)/h
  jac=np.zeros((len(affected)*7,len(active)*3));ra=np.repeat(np.arange(len(affected)*7),9)
  ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9)
  la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9)
  np.add.at(jac,(ra[la.ravel()],ca[la]),-g[la]);np.add.at(jac,(ra[lb.ravel()],cb[lb]),g[lb]);last[:]=[q.copy(),out,jac[rows]];return last[1:]
 nv=len(active)*3
 if nv>800:print('too many variables',nv);break
 result=minimize(lambda q:float(q@q),np.zeros(nv),jac=lambda q:2*q,method='SLSQP',bounds=[(-trust,trust)]*nv,constraints=[{'type':'ineq','fun':lambda q:calc(q)[0],'jac':lambda q:calc(q)[1]}],options={'maxiter':100,'ftol':1e-12})
 U=Y.copy();U[active]+=result.x.reshape(-1,3);q,*_=evaluate(U);hist.append(dict(it=it,success=bool(result.success),message=str(result.message),active=len(active),constraints=len(rows),key=q));print(hist[-1],flush=True)
 if (q[0],q[1])<(bestKey[0],bestKey[1]):best=U.copy();bestKey=q
 if q[1]<key[1]or q[0]<key[0]:Y=U
 if time.time()-ts>180:break
out=tag+'-nonlinear2100';assert np.array_equal(best[fixed],ref);d={k:z[k]for k in z.files};d['field']=best;np.savez_compressed(D/(out+'.npz'),**d);(G/(out+'.json')).write_text(json.dumps(dict(scope=__doc__,initial=initial,best=bestKey,history=hist,releaseReady=False),indent=2));print('DONE',bestKey)
