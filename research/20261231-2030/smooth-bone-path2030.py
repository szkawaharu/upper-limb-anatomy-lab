"""Source geodesic Lipschitz envelope of pointwise safe path fractions.
Only decrease fractions from the sampled contiguous bone-aware path;
smooth soft guide transition without changing any true owner positions.
This is not a piecewise affine material map or a continuous bone proof.
"""
from pathlib import Path
import numpy as np,json,hashlib,heapq,sys
D=Path('../grid2030');P=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest();p=Path(sys.argv[1]);z=np.load(p);meta=json.load(open(p.with_suffix('.json')));X=z['source'];reference=z['reference'];stock=z['stock'];alpha=z['alpha'];owner=z['owner'];nraw=meta['rawCount'];s=json.load(open(R/'receipt.json'));rec=next(x for x in s['source']if x['id']=='v60DeltPost');F=np.fromfile(P/'v60DeltPost-faces.bin','<u4').reshape(-1,3);Fc=np.fromfile(R/'reference'/rec['files']['faces']['name'],'<u4').reshape(-1,3)+nraw;faces=np.concatenate([F,Fc]);E=np.unique(np.sort(faces[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=np.linalg.norm(X[E[:,1]]-X[E[:,0]],axis=1);adj=[[]for _ in X]
for (i,j),d in zip(E,L):adj[i].append((int(j),float(d)));adj[j].append((int(i),float(d)))
X0=X[:nraw][F];l0=np.linalg.norm(X0[:,[1,2,0]]-X0,axis=2);a0=np.linalg.norm(np.cross(X0[:,1]-X0[:,0],X0[:,2]-X0[:,0]),axis=1)
def rms(p):return float(np.sqrt(np.mean(np.sum((p[:nraw]-stock[:nraw])**2,axis=1))))
def envelope(k):
 a=alpha.copy();heap=[(float(x),i)for i,x in enumerate(a)];heapq.heapify(heap)
 while heap:
  value,i=heapq.heappop(heap)
  if value>a[i]+1e-14:continue
  for j,d in adj[i]:
   q=value+k*d
   if q<a[j]-1e-14:a[j]=q;heapq.heappush(heap,(q,j))
 # Owner target=reference exactly, so decreasing its fraction cannot move it.
 assert np.all(a<=alpha+1e-12)and np.all(a>=0)
 target=reference+a[:,None]*(stock-reference);assert np.array_equal(target[owner],reference[owner]);l=np.linalg.norm(target[:nraw][F][:,[1,2,0]]-target[:nraw][F],axis=2)/l0;f=target[:nraw][F];area=np.linalg.norm(np.cross(f[:,1]-f[:,0],f[:,2]-f[:,0]),axis=1)/a0
 q=dict(scope=__doc__,seed=meta['seed'],mode=meta['mode']+f'-smooth{k:g}',marginMm=meta['marginMm'],steps=meta['steps'],rawCount=nraw,virtualCount=len(X)-nraw,overallRawStartRMSMm=meta['overallRawStartRMSMm'],overallRawTargetRMSMm=rms(target),fieldSHA=meta['fieldSHA'],targetSHA=H(target.tobytes()),fractionQuantiles=np.quantile(a,[0,.1,.25,.5,.75,.9,1]).tolist(),rawEdgeViolations=int(((l<.5)|(l>2)).sum()),rawAreaViolations=int(((area<.5)|(area>2)).sum()),maxEdge=float(l.max()),maxArea=float(area.max()),releaseReady=False)
 out=p.with_name(p.stem+f'-smooth{k:g}.npz');np.savez_compressed(out,target=target,alpha=a,source=X,reference=reference,stock=stock,owner=owner);out.with_suffix('.json').write_text(json.dumps(q,indent=2));return q
for k in [.02,.04,.08]:print(envelope(k))
