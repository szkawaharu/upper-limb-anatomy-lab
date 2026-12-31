"""Bounded uniform backtracking of a contact-cut diagnostic. The alpha5 baseline is unchanged and the exact contact/bone checks remain independent."""
from pathlib import Path
import numpy as np,json,sys,itertools
D=Path('../grid1400');G=Path('../grid2200');a=np.load(D/'mid-contact-alpha-polish2130-5.npz');name=sys.argv[1];z=np.load(D/(name+'.npz'));Y=a['field'];d=z['field']-Y
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
n=a['n'];h=float(a['step']);T=a['referenceRotation'];ia,ib=tetra_edges(n);A=J(Y,ia,ib,h);B=J(d,ia,ib,h);rows=[];best=None
for t in [1,.95,.9,.8,.7,.6,.5,.4,.3,.2,.1,.05,.025,.0125,.00625]:
 q=met(A+t*B);M=T.T@(A+t*B);e=np.linalg.eigvalsh((M+M.transpose(0,2,1))/2)[:,0];q.update(t=t,monoBad=int((e<.005).sum()));rows.append(q);print(t,q['badTets'],q['monoBad'],flush=True)
 if not(q['badTets']or q['monoBad']):
  best=t;break
if best:
 meta={k:z[k]for k in z.files};meta['field']=Y+best*d;np.savez_compressed(D/'ray-guide-backtrack2200.npz',**meta)
(G/'ray-guide-backtrack2200.json').write_text(json.dumps(dict(scope=__doc__,seed=name,best=best,rows=rows,releaseReady=False),indent=2))
