"""Analytic cosine-gradient objective for visible chart seams that were
planar in the same original source triangle. No anatomical surface
reassignment: only a soft free-surface directional goal, independently
check exact material/contact/bones and rendered contour."""
from pathlib import Path
import numpy as np,json,gzip,sys,os
D=Path('../grid1400');G=Path('../grid2300');S=.00555
tag=sys.argv[1] if len(sys.argv)>1 else 'direct-guided-wide-mid-feedback2230';threshold=float(sys.argv[2])if len(sys.argv)>2 else 45
wits=json.load(gzip.open(os.environ.get('QA_CREASE_WITNESSES',str(G/'crease-visible-witnesses2300.json.gz'))));z=np.load(D/(tag+'.npz'));Y=z['field'];owners=np.union1d(z['pinScapula'],z['pinHumerus']);src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')])
rows=[];summary=[]
def unitnorm(X):
 u=X[1]-X[0];v=X[2]-X[0];n=np.cross(u,v);l=np.linalg.norm(n);assert l>1e-12;return u,v,n/l,l
def grad_normal(t,nOther):
 u,v,n,l=unitnorm(t);cos=n@nOther;g=(nOther-cos*n)/l;gb=np.cross(v,g);gc=np.cross(g,u);return np.array([-gb-gc,gb,gc])
for k in ['v60DeltMid','v60DeltPost']:
 P=D/(tag+'-parts');X=np.fromfile(P/f'{k}-source-mm.bin','<f8').reshape(-1,3);A=np.fromfile(P/f'{k}-decoded.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3)
 a=[q for q in wits if q['tag']==tag and q['muscle']==k and q['dihedralDeg']>threshold]
 Gv=np.zeros_like(X);active=0
 for r in a:
  f0,f1=r['adjacentFaces'];T0=A[F[f0]];T1=A[F[f1]];n0=unitnorm(T0)[2];n1=unitnorm(T1)[2];cos=n0@n1
  u=grad_normal(T0,n1);v=grad_normal(T1,n0);ix=np.r_[F[f0],F[f1]];g=np.vstack([u,v]);i=np.unique(ix);local=np.zeros((len(i),3));np.add.at(local,np.searchsorted(i,ix),g)
  # Normalize per-edge gradient to avoid tiny subdivision triangles dominating.
  # Weight long, sharp, visible seams more than insignificant single-pixel edges.
  w=r['sourceLengthMm']*(r['dihedralDeg']/threshold)**2*len(r['views'])
  if np.linalg.norm(local)<1e-12:continue
  Gv[i]+=local*w/np.linalg.norm(local);active+=1
 sel=np.flatnonzero(np.linalg.norm(Gv,axis=1)>1e-10);mag=np.linalg.norm(Gv[sel],axis=1);j,w=weights(X[sel],z['lo'],z['n'],float(z['step']));free=((~np.isin(j,owners))&(w>1e-12)).any(1)
 agg=np.zeros_like(Y)
 for p in range(len(j)):np.add.at(agg,j[p],w[p,:,None]*Gv[sel[p]])
 summary.append(dict(muscle=k,visibleSeams=len(a),activeDerivativeEdges=active,sourceVertices=len(sel),freeSourceVertices=int(free.sum()),freeNodeGradientNorm=float(np.linalg.norm(agg[np.setdiff1d(np.arange(len(Y)),owners)]))))
 for i in np.flatnonzero(free):
  v=int(sel[i]);g=Gv[v];target=g/np.linalg.norm(g) # 1mm soft unit goal for linear objective
  rows.append(dict(muscle=k,source=X[v].tolist(),current=A[v].tolist(),safeDelta=target.tolist(),safeAlpha=1.,visibilityWeight=float(np.linalg.norm(g)),sourceVertex=v))
 print(summary[-1],flush=True)
Path(os.environ.get('QA_CREASE_GUIDE',str(G/'crease-guide2300.json'))).write_text(json.dumps(dict(scope=__doc__,kind='crease',candidate=tag,thresholdDeg=threshold,rows=rows,summary=summary,releaseReady=False),indent=2))
