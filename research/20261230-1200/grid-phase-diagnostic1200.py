"""Select a grid phase from original source-only geometric proximity to
coordinate and Freudenthal diagonal planes. Diagnostic to reduce tiny
partition fragments at Float32 scale, never an anatomy alteration or
proof of future map/contact."""
from pathlib import Path
import numpy as np,json,hashlib,itertools
D=Path('../../work1200/results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/.00555;F=rd('faces').astype(int);g=np.load(D/'constrained-witness-fixed-8-0.2-300-0.49-0.171200.npz');h=8.;lo=g['origin'];hi=lo+h*(g['sourceShape']-1)
inside=((X>=lo-h)&(X<=hi+h)).all(1);x=X[inside]
def fam(x):return np.c_[x,x[:,0]-x[:,1],x[:,0]-x[:,2],x[:,1]-x[:,2]]
A=np.sort(fam(x)%h,axis=0);AA=[np.r_[a-h,a,a+h]for a in A.T]
def vertexcounts(ph):
 p=fam(ph[None])[0]%h;ds=[]
 for tol in [1e-5,1e-4,5e-4,.001,.005,.01]:
  ds.append(sum(int(np.searchsorted(a,k+tol,'right')-np.searchsorted(a,k-tol,'left'))for a,k in zip(AA,p)))
 return ds
rng=np.random.default_rng(1200);phases=np.r_[np.zeros((1,3)),rng.integers(0,32768,(4096,3))/4096.]
rank=sorted([(tuple(vertexcounts(p)),i)for i,p in enumerate(phases)])
# Edge intersections from six plane families; close (but nonidentical) 
# crossings can create narrow pieces even when no original vertex is close.
E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);E=E[inside[E].all(1)];a,b=X[E[:,0]],X[E[:,1]];length=np.linalg.norm(b-a,axis=1);A0=fam(a);A1=fam(b)
def edgecounts(ph):
 p=fam(ph[None])[0]%h;u=(A0-p)/h;v=(A1-p)/h;dif=v-u;low=np.minimum(u,v);high=np.maximum(u,v);ts=[]
 # Handle all intersections (long original edges may cross >1 plane).
 for k in range(1,int(np.ceil((high-low).max()))+1):
  z=np.floor(low)+k;t=np.divide(z-u,dif,out=np.full_like(u,np.nan),where=dif!=0);t[(z>=high)|(t<=0)|(t>=1)]=np.nan
  ts.append(t)
 T=np.sort(np.concatenate(ts,axis=1),axis=1);delta=(T[:,1:]-T[:,:-1])*length[:,None];near=delta[(delta>1e-10)&np.isfinite(delta)]
 return [int((near<t).sum())for t in [1e-5,1e-4,5e-4,.001,.005,.01]],int(np.isfinite(T).sum())
rows=[]
for i in [0]+[i for v,i in rank[:16] if i!=0]:
 p=phases[i];v=vertexcounts(p);e,ec=edgecounts(p);row={'phaseMm':p.tolist(),'vertexNearCounts':v,'edgeNearCounts':e,'crossings':ec};rows.append(row);print(row,flush=True)
best=min(rows,key=lambda r:tuple(np.asarray(r['vertexNearCounts'])+np.asarray(r['edgeNearCounts'])));res={'scope':__doc__,'thresholdsMm':[1e-5,1e-4,5e-4,.001,.005,.01],'sourceVerticesInRegion':len(x),'sourceEdgesInRegion':len(E),'sampledPhases':len(phases),'rows':rows,'selected':best,'releaseReady':False};(D/'grid-phase-diagnostic1200.json').write_text(json.dumps(res,indent=2));print('selected',best,flush=True)
