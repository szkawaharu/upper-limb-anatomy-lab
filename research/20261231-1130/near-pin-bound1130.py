"""Necessary lower bound on source-near inter-chart pair separation at 90°.
Only direct pin-to-source-point chords entirely contained in the retained
regular chart cells are eligible. Every cell's certified map slope ≤2
then bounds mapped chord length. This is a numerical screening with a
conservative 0.1mm reporting margin, not exact proof of physical tissue
or infeasibility of alternative models. Source closeness is a soft guide.
"""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
from scipy.spatial import cKDTree
P=Path('research/20261231-1000/component-grid1000.py');sp=importlib.util.spec_from_file_location('g',P);g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g)
O=Path('../grid1100');z=np.load('../grid1130/source-coupling1130.npz');A=z['a'];B=z['b'];G=z['groups']
def allcells(a,b,lo,n,h,active):
 v=(a-lo)/h;w=(b-lo)/h;d=w-v; t=[0.,1.]
 for k in range(3):
  if abs(d[k])>1e-12:
   for i in range(max(0,int(np.ceil(min(v[k],w[k])))),min(n[k],int(np.floor(max(v[k],w[k])))+1)):
    x=(i-v[k])/d[k]
    if 0<x<1:t.append(x)
 t=np.unique(t);m=(t[:-1]+t[1:])*.5;xyz=v+m[:,None]*d;q=np.floor(xyz).astype(int);q=np.minimum(q,n-2)
 if (q<0).any()or(q>=n-1).any():return False
 return bool(active[tuple(q.T)].all())
def run(mode):
 n=len(A);out=[];cand={}
 for c in [0,7,8]:
  h=8 if c==7 else 16;ph='110'if c==7 else'000';x=np.load(O/f'cont-g{c}-fixed-h{h}-p{ph}.npz')
  lo,dim,ret=x['lo'],x['n'],x['retained'];sel=(g.grp[g.ids]==c)&((g.owners!=1)if mode=='slide'else True)
  ids=g.ids[sel];own=g.owners[sel];pin=g.X[ids];dest=pin.copy()
  for k in [1,2]:dest[own==k]=g.transform(pin[own==k],k,g.rigs[90])
  tree=cKDTree(pin);i,s=np.where(G==c);point=np.where(s[:,None]==0,A[i],B[i]);D,I=tree.query(point,k=min(12,len(pin)))
  for r,k in enumerate(i):
   rows=[]
   for j,di in zip(np.atleast_1d(I[r]),np.atleast_1d(D[r])):
    if allcells(point[r],pin[j],lo,dim,h,ret):rows.append((int(ids[j]),float(di),dest[j]))
   cand[(int(k),int(s[r]))]=rows
  print(mode,c,'eligible rows',sum(bool(cand[(int(k),int(j))])for k,j in zip(i,s)),len(i),flush=True)
 for i in range(n):
  x,y=cand[i,0],cand[i,1]
  if not x or not y:continue
  d0=np.linalg.norm(A[i]-B[i]);p=np.stack([q[2]for q in x]);q=np.stack([q[2]for q in y]);d=np.linalg.norm(p[:,None]-q[None],axis=2)-2*(np.array([t[1]for t in x])[:,None]+np.array([t[1]for t in y])[None,:]);k,j=np.unravel_index(np.argmax(d),d.shape)
  gap=float(d[k,j])-2*d0;out.append({'pointPair':i,'groups':G[i].tolist(),'sourceGapMm':float(d0),'lowerBoundMm':float(max(0,d[k,j])),'excessOverTwiceSourceMm':float(gap),'pinA':x[k][0],'pinB':y[j][0]})
 viol=[r for r in out if r['excessOverTwiceSourceMm']>.1]
 return {'mode':mode,'pairsWithEligibleChords':len(out),'excessAbove0p1Mm':len(viol),'worst':sorted(viol,key=lambda r:r['excessOverTwiceSourceMm'],reverse=True)[:20],'scope':__doc__}
# This is a diagnostic that may take a minute; no release claims.
r={'scope':__doc__,'rows':[run(x)for x in ['fixed','slide']],'sourceCouplingSHA':hashlib.sha256(Path('../grid1130/source-coupling1130.npz').read_bytes()).hexdigest()}
Path('../grid1130/near-pin-bound1130.json').write_text(json.dumps(r,indent=2));print(r)
