"""Combine two independently feasible local common maps only as a new
diagnostic. Both original owner sets unchanged; no compositional safety
assumption: full independent exact checks and visual comparison required."""
from pathlib import Path
import numpy as np,json,hashlib,itertools
D=Path('../grid1400');G=Path('../grid2230');base='mid-contact-alpha-polish2130-5';a=np.load(D/(base+'.npz'));p=np.load(D/'direct-guarded-guide2230-post.npz');q=np.load(D/'direct-guarded-guide-repair2230-mid.npz');Y=a['field'];d0=p['field']-Y;d1=q['field']-Y;n=a['n'];h=float(a['step']);T=a['referenceRotation'];owners=np.union1d(a['pinScapula'],a['pinHumerus'])
for x in [p,q]:
 for k in ['lo','n','step','pinScapula','pinHumerus','posteriorFrozenNodes','referenceRotation']:assert np.array_equal(a[k],x[k])
 assert np.array_equal(x['field'][owners],Y[owners])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
ia,ib=tetra_edges(n);A=J(Y,ia,ib,h);B=J(d0,ia,ib,h);C=J(d1,ia,ib,h);rows=[];best=None
for t0,t1 in [(1,1),(1,.75),(.75,1),(.75,.75),(1,.5),(.5,1),(.5,.5),(1,.25),(.25,1)]:
 j=A+t0*B+t1*C;x=met(j);ev=np.linalg.eigvalsh((T.T@j+(T.T@j).transpose(0,2,1))*.5)[:,0];x.update(postScale=t0,midScale=t1,monoBad=int((ev<.005).sum()));rows.append(x);print(t0,t1,x['badTets'],x['monoBad'],flush=True)
 if not (x['badTets']or x['monoBad']):
  best=(t0,t1,x);break
out=dict(scope=__doc__,base=base,overlapNodes=int(np.sum(np.any(d0!=0,axis=1)&np.any(d1!=0,axis=1))),rows=rows,releaseReady=False)
if best:
 t0,t1,x=best;U=Y+t0*d0+t1*d1;assert np.array_equal(U[owners],Y[owners]);kw={k:a[k]for k in a.files};kw['field']=U;kw['locallyReleasedPosteriorNodes']=np.union1d(p['locallyReleasedPosteriorNodes'],q['locallyReleasedPosteriorNodes']);f=D/'combine-direct2230.npz';np.savez_compressed(f,**kw);out.update(best=x,fileSHA=hashlib.sha256(f.read_bytes()).hexdigest())
(G/'combine-direct2230.json').write_text(json.dumps(out,indent=2))
