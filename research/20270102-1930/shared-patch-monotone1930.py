"""Actual source-material boundary trace necessary monotone test.
An arbitrary 3x3 matrix with entries in [-1,1] is a relaxation of a proper
rotation. A negative optimum for this relaxed max-min problem rules out
any single rotation for these sampled anchors, pending exact witnesses.
No change of acceptance criteria or anatomical owner assignment.
"""
from pathlib import Path
import numpy as np,json,gzip,sys
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
src=Path('research/20270102-1930/shared-patch-screen1930.py').read_text();exec(src[:src.index('records=[]')])
def getanchors(lo,hi):
 AD=np.r_[side_points(rawD,FD,lo,hi),side_points(rawM,FM,lo,hi)];AS=side_points(rawS,FS,lo,hi)
 pD=dX[inside(dX,lo,hi)];pY=dY[inside(dX,lo,hi)];pS=staticX[inside(staticX,lo,hi)]
 X=np.r_[AD,pD,AS,pS];Y=np.r_[evalz(d,AD),pY,evalz(c,AS),pS]
 return X,Y,len(AD)+len(pD)
rec=[]
for lo,hi in [(np.array([72.,273.,33.]),np.array([99.,291.,87.])),(np.array([69.,270.,30.]),np.array([102.,294.,90.])),(np.array([66.,267.,27.]),np.array([105.,297.,93.]))]:
 X,Y,split=getanchors(lo,hi);i,j=np.triu_indices(len(X),1);xx=X[i]-X[j];yy=Y[i]-Y[j];rr=np.sum(xx*xx,1);sel=rr>1e-12;i=i[sel];j=j[sel];xx=xx[sel];yy=yy[sel];rr=rr[sel];xx/=np.sqrt(rr)[:,None];yy/=np.sqrt(rr)[:,None]
 # inequality g <= y^T M x / |x|²
 def values(M):return np.einsum('ij,ij->i',xx@M.T,yy)
 def rows(k):return np.c_[(-yy[k,:,None]*xx[k,None,:]).reshape(-1,9),np.ones(len(k))]
 rr2=np.linalg.norm(yy,axis=1);positive=rr2>2+1e-8
 chosen=np.unique(np.linspace(0,len(i)-1,100,dtype=int));history=[];sol=None
 for step in range(12):
  sol=linprog(np.r_[np.zeros(9),-1.],A_ub=rows(chosen),b_ub=np.zeros(len(chosen)),bounds=[(-1,1)]*9+[(None,None)],method='highs');assert sol.success
  vv=values(sol.x[:9].reshape(3,3));idx=np.argpartition(vv, min(120,len(vv)-1))[:120];history.append(dict(step=step,relaxedUpper=float(sol.x[-1]),globalMin=float(vv.min()),active=len(chosen)));print(lo.tolist(),step,sol.x[-1],vv.min(),len(chosen),flush=True)
  if sol.x[-1]<.005-1e-5 or vv.min()>=sol.x[-1]-1e-7:break
  chosen=np.union1d(chosen,idx)
 dual=-sol.ineqlin.marginals;active=np.flatnonzero(dual>1e-9);witness=[]
 for k in active:
  v=chosen[k];a,b=int(i[v]),int(j[v]);witness.append(dict(a=a,b=b,weight=float(dual[k]),aChart='D'if a<split else'S',bChart='D'if b<split else'S',sourceA=X[a].tolist(),sourceB=X[b].tolist(),targetA=Y[a].tolist(),targetB=Y[b].tolist(),inequality=rows(np.array([v]))[0,:9].tolist()))
 # dual certificate upper bound sum weighted normalized coefficient abs,
 # since matrix entries individually bounded [-1,1].
 coeff=np.sum([np.array(x['inequality'])*x['weight'] for x in witness],axis=0)
 upper=float(np.abs(coeff).sum()/sum(x['weight']for x in witness))
 # All-zero M gives min 0, so impossibility manifests as upper near0.
 z=dict(lo=lo.tolist(),hi=hi.tolist(),actualAnchors=len(X),dAnchors=split,noncoincidentPairs=len(i),actualPair2LipViolations=int(positive.sum()),actualPair2LipMax=float(rr2.max()),relaxedRotationUpperBound=float(sol.x[-1]),dualBoxUpperBound=upper,history=history,activeWitness=witness,releaseReady=False)
 rec.append(z);print('RESULT',z['relaxedRotationUpperBound'],upper,len(witness),'2Lip',z['actualPair2LipViolations'],flush=True)
 (out/'shared-patch-monotone1930.json').write_text(json.dumps(dict(scope=__doc__,boxes=rec),indent=2)+'\n')
