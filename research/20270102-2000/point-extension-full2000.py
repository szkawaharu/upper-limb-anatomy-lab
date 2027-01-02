"""Necessary common-map extension at individual unassigned grid nodes.
At each tested source node, check existence of *any* target satisfying the
2-Lipschitz balls and strong-monotone halfspaces from every exact forced
anchor. Independent of local tetra optimizer. No full-field sufficiency.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,sys,time
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
O=Path('../grid2000');cert=O/(sys.argv[1]if len(sys.argv)>1 else 'shared-boundary-exact2000.json.gz');q=json.loads(gzip.decompress(cert.read_bytes()))
lo=np.array([float(Q(x))for x in q['lo']]);h=float(Q(q['h']));n=np.array(q['n']);node=np.indices(n).reshape(3,-1).T*h+lo;F={int(i):[float(Q(v))for v in b]for i,a,b in q['forms']if not a};ids=np.array(sorted(F));X=node[ids];Y=np.array([F[i]for i in ids]);T=Rotation.from_rotvec(json.load(open(O/(cert.stem.replace('.json','')+'-gauge.json')))['bestRotation']).as_matrix()
idx=np.indices(n).reshape(3,-1).T
# First 3mm representative grid inside patch plus all nodes on patch boundary,
# then optional full grid; fixed anchors need not be solved again.
full=len(sys.argv)>2 and sys.argv[2]=='full'
sel=np.flatnonzero(np.ones(len(node),bool)if full else ((idx%2==0).all(1)|(((idx==0)|(idx==n-1)).any(1)&((idx%2==0).sum(1)>=2))))
sel=np.setdiff1d(sel,ids)
pointGuide=np.zeros_like(node);pointGuide[ids]=Y;pointMask=np.zeros(len(node),bool);pointMask[ids]=True
good=0;fail=[];unknown=[];iters=0;worst=0;ts=time.time()
for k,i in enumerate(sel):
 d=node[i]-X;dist=np.linalg.norm(d,axis=1);assert dist.min()>0;v=d@T.T/dist[:,None];A=-v;b=-np.sum(v*Y,1)-.005*dist
 lo0=(Y-2*dist[:,None]).max(0);hi0=(Y+2*dist[:,None]).min(0)
 # LP optimized shared nonnegative slack, including exact mono and
 # necessary axis box (box kept hard, legal from every ball).
 if (lo0>hi0+1e-9).any():fail.append(dict(node=int(i),kind='axis-box',lo=lo0.tolist(),hi=hi0.tolist()));continue
 bounds=[(float(a),float(max(a,b)))for a,b in zip(lo0,hi0)]+[(None,None)]
 cutA=[];cutB=[];c0=np.array([0.,0.,0.,1.]);solution=None
 for t in range(25):
  AA=np.r_[A,np.array(cutA).reshape(-1,3)];BB=np.r_[b,cutB];res=linprog(c0,A_ub=np.c_[AA,-np.ones(len(AA))],b_ub=BB,bounds=bounds,method='highs');iters+=1
  if not res.success:unknown.append(dict(node=int(i),message=res.message));break
  y=res.x[:3];slack=res.x[3];dd=y-Y;norm=np.linalg.norm(dd,axis=1);err=norm-2*dist;j=int(err.argmax());mo=float((A@y-b).max());worst=max(worst,slack)
  if slack>1e-7:
   # Numerical lower bound for relaxed cut system; not a rational proof.
   fail.append(dict(node=int(i),source=node[i].tolist(),slack=float(slack),cutCount=len(cutA),numericalWitness=y.tolist(),monoError=mo,ballError=float(err[j])));break
  if max(float(err[j]),mo)<=1e-7:
   good+=1;solution=y;pointGuide[i]=y;pointMask[i]=True;break
  js=np.flatnonzero(err>1e-7)
  if len(js)>12:js=js[np.argpartition(err[js],-12)[-12:]]
  for j in js:
   a=dd[j]/norm[j];cutA.append(a);cutB.append(float(a@Y[j]+2*dist[j]))
 else:unknown.append(dict(node=int(i),source=node[i].tolist(),message='cut iteration bound'))
 if k%250==0:print(k,len(sel),'good',good,'failure',len(fail),'unknown',len(unknown),'seconds',round(time.time()-ts,1),flush=True)
 if len(fail)>=20:break
 if time.time()-ts>180:break
r=dict(scope=__doc__,certificate=cert.name,fullRequested=full,tested=good+len(fail)+len(unknown),selected=len(sel),good=good,failures=fail,unknown=unknown,maximumRelaxedCutSlack=worst,totalLP=iters,seconds=time.time()-ts,releaseReady=False);print({k:v for k,v in r.items()if k not in ['failures','unknown']},flush=True);(O/(cert.stem.replace('.json','')+'-point-extension-full.json')).write_text(json.dumps(r,indent=2)+'\n')

# This is a set of independently feasible point targets only, NOT a
# continuous field, not a material/geometry candidate and not a failed
# field used as initializer. Store exact-boundary-compatible GUIDE samples.
np.savez_compressed(O/(cert.stem.replace('.json','')+'-independent-point-guides.npz'),guide=pointGuide,valid=pointMask,source=node,certificate=cert.name)
