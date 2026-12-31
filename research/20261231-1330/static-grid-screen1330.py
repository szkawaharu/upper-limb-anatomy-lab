"""Finer computational cage screening with EXACT same 56,829 raw
static-proxy points and no attachment reassignment. Exact raw atlas
canonical rational weights; compare conservative explicit support node
freeze and 2x within-tetra projected same-point bounds. A lower bound
failure is not anatomical infeasibility; reduced count is not a solution."""
from pathlib import Path
import numpy as np,json,hashlib
from fractions import Fraction as Q
from math import lcm
O=Path('../grid1300');P=O/'serratus';D=Path('../grid1330');raw=np.fromfile(P/'rawAtlas.bin','<f8').reshape(-1,3);S=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3);static=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);assert len(raw)==len(S)==len(static)
# Exact affine coordinates rational from native F32, not rounded source.
rat=[tuple(Q(float(v))for v in row)for row in raw];s=Q(111,20000)
exact=[(-(a+14),Q(17,10)/s+c-1341,b+72+Q(2,25)/s)for a,b,c in rat]
den=lcm(*(max(x[k].denominator for x in exact)for k in range(3)),111)
# The max denominator per axis is sufficient only because all raw
# denominators are dyadic times 111; verify divisibility individually.
assert all(den%x.denominator==0 for row in exact for x in row)
U=np.array([[v.numerator*(den//v.denominator)for v in r]for r in exact],dtype='int64');assert np.max(np.abs(U/den-S))<1e-10
q=json.load(open(D/'serratus-visible-source1330.json'));out=[];details=[]
for h in [12,8,6,4,3]:
 # Cage grid encloses all source points plus one cell.
 lo=np.floor_divide(U.min(0),h*den)*h-h;hi=(-np.floor_divide(-U.max(0),h*den))*h+h;n=(hi-lo)//h+1;N=int(np.prod(n));H=h*den
 def weights_exact(U):
  t=U-lo*den;i=np.floor_divide(t,H);i=np.minimum(i,n-2);u=t-i*H;o=np.argsort(-u,axis=1,kind='stable');z=np.take_along_axis(u,o,axis=1);w=np.c_[H-z[:,0],z[:,0]-z[:,1],z[:,1]-z[:,2],z[:,2]]
  i1=i.copy();i1[np.arange(len(i)),o[:,0]]+=1;i2=i1.copy();i2[np.arange(len(i)),o[:,1]]+=1;j=np.ravel_multi_index(np.stack([i,i1,i2,i+1],1).transpose(2,0,1),tuple(n));assert np.all(w>=0)and np.all(w.sum(1)==H)
  return j,w
 j,w=weights_exact(U[static]);pins=np.unique(j[w>0]);mask=np.zeros(N,bool);mask[pins]=True
 # As a witness lower-bound rank, modular row elimination over integers.
 # Skip unnecessary enormous ranks; exact support screen remains valid
 # as a conservative explicit freeze (not a forced-rank proof).
 rank=None
 if h>=6:
  idx={int(k):i for i,k in enumerate(pins)};B={};P0=2147483647
  sel=np.argsort(np.sum(w>0,axis=1),kind='stable')
  for i in sel:
   v={idx[int(k)]:int(x)%P0 for k,x in zip(j[i],w[i])if int(x)%P0}
   while v:
    k=min(v);x=v[k]
    if k not in B:
     r=pow(x,-1,P0);B[k]={j:y*r%P0 for j,y in v.items()};break
    for j0,y in B[k].items():
     a=(v.get(j0,0)-x*y)%P0
     if a:v[j0]=a
     elif j0 in v:del v[j0]
   if len(B)==len(pins):break
  rank=len(B)
 row={'hMm':h,'gridNodes':N,'dims':n.tolist(),'sourceStaticPoints':int(static.sum()),'staticSupportNodes':len(pins),'modularRankLowerBound':rank,'rankFull':rank==len(pins),'views':[]};node=np.indices(tuple(n)).reshape(3,-1).T*h+lo
 for mode in ['fixed','slide']:
  rc=json.load(open(O/'ci-samebody'/mode/'receipt.json'))
  for view in ['lateral','oblique']:
   a=[x for x in q['samples']if x['mode']==mode and x['view']==view and x['sourceDistanceMm']<=.5];X=np.array([x['nativePointMm']for x in a]);Y=np.array([x['stockPosePointMm']for x in a]);t=(X-lo)/h;i=np.floor(t).astype(int);u=t-i;o=np.argsort(-u,axis=1,kind='stable');zz=np.take_along_axis(u,o,axis=1);w0=np.c_[1-zz[:,0],zz[:,0]-zz[:,1],zz[:,1]-zz[:,2],zz[:,2]];i1=i.copy();i1[np.arange(len(i)),o[:,0]]+=1;i2=i1.copy();i2[np.arange(len(i)),o[:,1]]+=1;js=np.ravel_multi_index(np.stack([i,i1,i2,i+1],1).transpose(2,0,1),tuple(n));f=mask[js];free=w0*~f;cam=next(e['r']['camera']for e in rc['frames']if e['view']==view and not e['both']);axis=np.array([np.sin(cam['yaw'])*np.cos(cam['pitch']),np.sin(cam['pitch']),np.cos(cam['yaw'])*np.cos(cam['pitch'])]);proj=np.eye(3)-np.outer(axis,axis);dx=np.linalg.norm((Y-X)@proj,axis=1);loc=node[js];dist=np.linalg.norm(loc[:,:,None,:]-loc[:,None,:,:],axis=-1);r=3*np.einsum('nij,nj->ni',dist,free);r[~f]=np.inf;bound=r.min(1);known=np.isfinite(bound);bad=known&(dx-bound>1.);allstatic=known&(free.sum(1)<1e-12)
   row['views'].append({'mode':mode,'view':view,'samples':len(a),'sameTetStaticSupport':int(known.sum()),'fullyStatic':int(allstatic.sum()),'necessaryBoundFailIfExplicitFreeze':int(bad.sum()),'medianFreeWeight':float(np.median(free.sum(1))),'medianBoundMm':float(np.median(bound[known]))if known.any()else None,'rankProvesThisFullSupport':rank==len(pins)})
 out.append(row);print(row,flush=True)
(D/'static-grid-screen1330.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
