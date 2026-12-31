"""Research-only interpolation from exact material-feasible shared H6
chart toward bone guide; preserve exact true source owner nodes, and
only the already scoped local posterior release. Reject any material
or monotonicity failure, independently certify finite passing fields."""
from pathlib import Path
import numpy as np,json,sys,itertools,hashlib,time
D=Path('../grid1400');G=Path('../grid2100');a,b=sys.argv[1:3];x=np.load(D/(a+'.npz'));y=np.load(D/(b+'.npz'));assert all(np.array_equal(x[k],y[k])for k in ['lo','n','step','referenceRotation','pinScapula','pinHumerus','posteriorFrozenNodes']);T=x['referenceRotation'];n=x['n'];h=float(x['step']);fixed=np.union1d(x['pinScapula'],x['pinHumerus']);post=x['posteriorFrozenNodes'];release=y['locallyReleasedPosteriorNodes'];f=np.union1d(fixed,np.setdiff1d(post,release));assert np.array_equal(x['field'][f],y['field'][f]);d=y['field']-x['field']
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')]);ia,ib=tetra_edges(n)
A=J(x['field'],ia,ib,h);K=J(d,ia,ib,h);rows=[];best=0
for t in np.r_[np.arange(.05,1,.05),1.]:
 J0=A+t*K;rr=met(J0);M=T.T@J0;e=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];rr.update(t=float(t),monoMin=float(e.min()),monoBad=int((e<.005).sum()));rows.append(rr);print(t,rr['badTets'],rr['monoBad'],flush=True)
 if not(rr['badTets']or rr['monoBad']):best=float(t)
out=dict(scope=__doc__,baseline=a,guide=b,rows=rows,bestAlpha=best,releaseReady=False);(G/(b+'-blend2100.json')).write_text(json.dumps(out,indent=2))
if best:
 U=x['field']+best*d;assert np.array_equal(U[f],x['field'][f]);q={k:y[k]for k in y.files};q['field']=U;np.savez_compressed(D/(b+'-blend2100.npz'),**q);print('best',best,flush=True)
