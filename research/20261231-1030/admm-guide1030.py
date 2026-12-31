"""Fresh source-bound projected material ADMM with soft same-source posed
stock surface objective. This is an experimental optimizer, not a contact or
release certificate. Original true pin rows fixed; provisional sliding
proximity/depth are independently checked and required for slide.
"""
import importlib.util,sys,time,json,os
from pathlib import Path
import numpy as np
from scipy.sparse import diags,coo_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
P=Path('research/20261231-1030')
def load(n,f):
 s=importlib.util.spec_from_file_location(n,P/f);a=importlib.util.module_from_spec(s);s.loader.exec_module(a);return a
m=load('joint','coupled-contact1030.py');gm=load('guide','guide-objective1030.py');sm=load('guard','sliding-coupled-patch1030.py')
def run(c,w,iters):
 ch=m.charts[c];g=m.g;h=m.h;guide=gm.Guide(m,ch);guard=sm.Guard(m,c,ch,20 if c==7 else 40) if m.mode=='slide' and c in [7,8] else None
 N=ch.N;lam=.05;mu=1e-5;gw=20.;A=None
 if guard:
  A=coo_matrix((guard.pw.ravel(),(np.repeat(np.arange(len(guard.pj)),4),guard.pj.ravel())),shape=(len(guard.pj),N)).tocsr()
 # Material edge targets, stock soft quadratic, regularization on all
 # ambient cells. Increase guide in stages, never loosen original gates.
 Kmat=g.graph(ch.ia,ch.ib,N);Kall=ch.Kall;V=ch.V;sp=ch.support;target=ch.d
 def fit(w0,weightGuard):
  K=Kmat+lam*Kall+diags(np.full(N,mu))+w0*guide.K
  if A is not None:K=K+weightGuard*(A.T@A)
  fac=splu(K.tocsc());C=np.zeros((N,len(V)));C[sp]=V.T;Q=fac.solve(C);Sch=V@Q[sp];chf=cho_factor((Sch+Sch.T)*.5)
  def solve(rhs):
   Y=fac.solve(rhs);return Y+Q@cho_solve(chf,target-V@Y[sp])
  return solve
 def met(Y):
  q=m.mat.metrics(g.J(Y,ch.ia,ch.ib,h),ch.surf);s=guide.measure(Y);q['stockGuideRMSMm']=s['rmsMm'];q['stockGuideSquared']=s['squared'];q['stockGuideArea']=s['area'];q['sliding']=guard.measure(Y) if guard else {'patchGapCount':0,'signedDepthCount':0,'severity':0.};return q
 def score(q):return (q['negativeDetTets'],int(q['badTets']>0),q['sumViolationSquared']if q['badTets']else 0,int(q['sliding']['patchGapCount']+q['sliding']['signedDepthCount']>0),q['sliding']['severity']if q['sliding']['patchGapCount']+q['sliding']['signedDepthCount']else 0.,q['stockGuideRMSMm'])
 # Fresh material-local ARAP/guide field from original source only.
 Y=ch.Y0.copy();bestY=Y.copy();best=met(Y);hist=[{'it':0,**best}];t0=time.time();it=0
 for stage,w0 in enumerate([w*.1,w,w*.1,w*.02]):
  solve=fit(w0,gw);dual=np.zeros((len(ch.ia),3,3));ref=ch.ref
  for j in range(iters):
   J=g.J(Y,ch.ia,ch.ib,h);C=np.empty_like(J);C[ch.surf]=m.mat.area.proj((J+dual)[ch.surf]);C[~ch.surf]=g.project((J+dual)[~ch.surf]) if (~ch.surf).any()else np.empty((0,3,3))
   current=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(ch.bb,weights=current[:,k],minlength=N)-np.bincount(ch.aa,weights=current[:,k],minlength=N)for k in range(3)],1)+lam*Kall@ref+mu*ref+w0*guide.rhs
   if guard:
    Z,ne,ds,sd=guard.sliding(Y);d0=np.maximum(ds-(guard.target-.002),0);T=Z-d0[:,None]*(Z-ne)/np.maximum(ds[:,None],1e-12)
    for k in np.flatnonzero(sd<guard.signedTarget+.002):
     q=[0.,0.,0.];guard.fullDi.EvaluateGradient(Z[k],q);T[k]+=(guard.signedTarget[k]+.002-sd[k])*np.asarray(q)
    rhs+=gw*A.T@T
   Y=solve(rhs);J=g.J(Y,ch.ia,ch.ib,h);dual+=J-C;it+=1
   if it%20==0 or j==iters-1:
    q=met(Y);hist.append({'it':it,'stage':stage,'guideWeight':w0,**q})
    if score(q)<score(best):best=q;bestY=Y.copy()
    if it%100==0 or j==iters-1:print(m.mode,c,w,it,q['badTets'],q['negativeDetTets'],q['stockGuideRMSMm'],q['sliding'],flush=True)
 # Output a research candidate only. Full proof uses independent evaluator.
 Y=ch.project(bestY);pos=(ch.map(Y,g.X[ch.ix])*g.S).astype('<f4');assert np.array_equal(pos[np.searchsorted(ch.ix,ch.pin)],(ch.Ypin*g.S).astype('<f4'))
 f=m.O/f'admm-guide-{m.mode}-w{w:g}-g{c}.npz';np.savez_compressed(f,lo=ch.lo,n=ch.n,step=h,field=Y,sourceIndices=ch.ix,position=pos,retained=ch.occ,boundary=ch.surface)
 q={'scope':__doc__,'mode':m.mode,'group':c,'weight':w,'best':best,'history':hist,'file':f.name,'sha':g.H(f.read_bytes()),'fieldSHA':g.H(Y.tobytes()),'seconds':time.time()-t0,'releaseReady':False};f.with_suffix('.json').write_text(json.dumps(q,indent=2));print('DONE',f.name,best['stockGuideRMSMm'],best['badTets'],best['sliding'],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]))
