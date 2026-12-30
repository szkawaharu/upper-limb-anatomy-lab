"""Maximum exact-map vs original straight triangle chord deviation
evaluated on exact conforming child vertices; piecewise-affine difference
attains its convex norm maximum at these vertices. Float64 evaluation of
rational coordinates, numerical diagnostic."""
from pathlib import Path
import json,numpy as np,hashlib
D=Path('../../work1200/results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'));fa=m['files']['faces'];F=np.fromfile(P/fa['file'],fa['dtype']).reshape(fa['shape']).astype(int)
p=np.load(D/'common-source-partition1200.npz');CF=p['faces'];parent=p['parent']
B=np.load(D/'conforming-common-fixed1200-diagnostic.npz');X=B['source64'];N=lambda x:np.linalg.norm(x,axis=-1)
a=X[F[:,0]];b=X[F[:,1]]-a;c=X[F[:,2]]-a;l=N(b);u=b/l[:,None];d=(c*u).sum(1);v=c-d[:,None]*u;h=N(v);v=v/h[:,None];assert l.min()>0 and h.min()>0
rows=[];arr={}
for mode in ['fixed','slide']:
 B=np.load(D/f'conforming-common-{mode}1200-diagnostic.npz');Y=B['mapped64'];out=np.zeros(len(F))
 for i in range(0,len(CF),20000):
  ff=CF[i:i+20000];pa=parent[i:i+20000];x=X[ff]-a[pa,None];beta=np.einsum('ijk,ik->ij',x,v[pa])/h[pa,None];alpha=(np.einsum('ijk,ik->ij',x,u[pa])-beta*d[pa,None])/l[pa,None];pred=Y[F[pa,0]][:,None]+alpha[:,:,None]*(Y[F[pa,1]]-Y[F[pa,0]])[:,None]+beta[:,:,None]*(Y[F[pa,2]]-Y[F[pa,0]])[:,None]
  e=N(Y[ff]-pred).max(1);np.maximum.at(out,pa,e)
 row={'mode':mode,'maxMm':float(out.max()),'quantilesMm':np.quantile(out,[.5,.8,.9,.95,.99,1]).tolist(),'thresholds':{str(t):int((out>t).sum())for t in [.005,.01,.02,.05,.1,.2,.5]}};rows.append(row);arr[mode]=out;print(row,flush=True)
np.savez_compressed(D/'parent-chord-error1200.npz',**arr);(D/'parent-chord-error1200.json').write_text(json.dumps({'scope':__doc__,'rows':rows},indent=2))
