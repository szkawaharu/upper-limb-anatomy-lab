"""Check necessary source material/relative-distance bounds directly on
fixed model owner points, before iterative neutral solve. A failure is
model-internal, not a clinical claim."""
from pathlib import Path
import numpy as np,json
exec(Path('../../work1100/results/neutral-continuation1100.py').read_text().split('mode=sys.argv[1]')[0])
rows=[]
for mode in ['fixed','slide']:
 sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);pi=mp[pins[sel]];pin=np.zeros(n,bool);pin[pi]=True;E=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);ep=E[pin[E].all(1)];fp=f[pin[f].all(1)];pp=pin[pairs].all(1)
 for a0 in [0,.25,1,2,5,10]:
  v=x.copy();p0=exact_pins(a0,sel);v[pi]=p0;le=N(v[ep[:,0]]-v[ep[:,1]])/N(x[ep[:,0]]-x[ep[:,1]]);tri=x[fp];w=v[fp];ar=N(np.cross(w[:,1]-w[:,0],w[:,2]-w[:,0]))/N(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]));d0=N(v[pairs[pp,0]]-v[pairs[pp,1]]);low=d0<lo[pp]-.0001;high=d0>hi[pp]+.0001
  row={'mode':mode,'angle':a0,'fixedEdges':len(ep),'edgeBad':int(((le<.5)|(le>2)).sum()),'fixedFaces':len(fp),'areaBad':int(((ar<.5)|(ar>2)).sum()),'fixedRelativePairs':int(pp.sum()),'pairUpper':int(high.sum()),'pairLower':int(low.sum()),'pairMaxOver':float(np.max(d0-hi[pp],initial=0)),'pairMaxUnder':float(np.max(lo[pp]-d0,initial=0))}
  rows.append(row);print(row,flush=True)
(OUT/'neutral-pinned-envelope1100.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
