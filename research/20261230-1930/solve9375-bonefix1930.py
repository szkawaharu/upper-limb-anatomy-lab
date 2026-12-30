"""Research-only correction for observed slide scapula extra depth;
positive X-only source grid field from sample gradients, all true owner
and stationary/boundary nodes locked. Independent full audits judge."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.sparse import coo_matrix,hstack,vstack,eye,csr_matrix
from scipy.optimize import linprog
D=Path('work1930bonefix');A=Path('work1930advance');x=np.load(D/'scape-samples9375.npz');g=np.load(A/'minslack-field-slide-0.9375-main.npz');free=x['free'];lookup={int(i):j for j,i in enumerate(free)};nodeids=x['nodeids'];stencil=x['stencil'];F=x['faces'];fids=x['fids'];bary=x['bary'];s=x['sel'];N=len(free);ii=[];jj=[];val=[];b=[];tgt=.073
for j,k in enumerate(s):
 f=fids[k//len(bary)];v=F[f];w=bary[k%len(bary)];coef={}
 for a,wa in zip(v,w):
  for n,c in zip(nodeids[a],stencil[a]):
   if n>=0 and c:coef[int(n)]=coef.get(int(n),0.)+float(c*wa*x['gradient'][j,0])
 for n,c in coef.items():ii.append(j);jj.append(n);val.append(-c)
 b.append(-(float(x['extra'][j])-tgt))
C=coo_matrix((val,(ii,jj)),shape=(len(b),N)).tocsr()
# Smooth regularizer across 6-axis node edges, including zero exterior.
shape=tuple(map(int,g['sourceShape']));xyz=np.stack(np.unravel_index(free,shape),1);G=[];ri=[];ci=[];vv=[]
for i,v in enumerate(xyz):
 for ax in range(3):
  for sig in [-1,1]:
   q=v.copy();q[ax]+=sig
   if not np.all((q>=0)&(q<shape)):continue
   j=lookup.get(int(np.ravel_multi_index(tuple(q),shape)))
   if j is not None and j<i:continue
   row=len(G);ri.append(row);ci.append(i);vv.append(1.)
   if j is not None:ri.append(row);ci.append(j);vv.append(-1.)
   G.append([i,j])
E=coo_matrix((vv,(ri,ci)),shape=(len(G),N)).tocsr();I=eye(len(G),format='csr');zz=csr_matrix((len(b),len(G)))
AA=vstack([hstack([C,zz]),hstack([E,-I]),hstack([-E,-I])]).tocsr()
res=linprog(np.r_[np.ones(N),np.full(len(G),2.)],A_ub=AA,b_ub=np.r_[b,np.zeros(2*len(G))],bounds=[(0,.085)]*N+[(0,None)]*len(G),method='highs')
print(res.status,res.message,flush=True);assert res.success
d=res.x[:N];assert (C@d-np.array(b)).max(initial=0)<1e-8;W=g['mapped'].copy();W.reshape(-1,3)[free,0]+=d
lock=np.load('work1300/results/low-grid-owner-slide1300.npz')['locked'];assert np.array_equal(W.reshape(-1,3)[lock],g['mapped'].reshape(-1,3)[lock])
q={k:g[k]for k in g.files};q['mapped']=W;np.savez_compressed(A/'bonefix-field-slide-0.9375-main.npz',**q)
for k in ['local','fine']:
 src=A/(f'minslack-field-slide-0.9375-{k}.npz' if k=='local' else 'minslack-fine-slide-0.9375.npz');dst=A/(f'bonefix-field-slide-0.9375-{k}.npz' if k=='local' else 'bonefix-fine-slide-0.9375.npz')
 dst.unlink(missing_ok=True);dst.symlink_to(src.resolve())
r={'scope':__doc__,'sampleTargetMm':tgt,'samples':len(b),'activeNodes':int((d>1e-12).sum()),'maxNodeXCorrectionMm':float(d.max()),'maxPredictedExtraMm':float((x['extra']+C@d).max()),'allOwnerNodesUnchanged':True,'gridSHA':hashlib.sha256(W.tobytes()).hexdigest(),'releaseReady':False};(D/'bonefix-field9375.json').write_text(json.dumps(r,indent=2));print(r)
