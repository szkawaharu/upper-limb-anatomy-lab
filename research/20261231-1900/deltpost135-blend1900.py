"""Independent stock/screw guide blend screen with identical high135
source lattice and inherited humeral fixed points. Reject nonlinear
material violations, then separate raw/whole surface bone and contact
tests. No actual release."""
from pathlib import Path
import numpy as np,json,hashlib,itertools
D=Path('../grid1400');R=Path('../grid1900');a=np.load(D/'deltpost-a135-h12-mix0.25-1900.npz');b=np.load(D/'deltpost-a135-h12-mix0.85-1900.npz');assert all(np.array_equal(a[k],b[k])for k in ['lo','n','step','pinHumerus','referenceRotation'])
lo,n,h=a['lo'],a['n'],float(a['step']);T=a['referenceRotation'];pin=a['pinHumerus']
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
ia,ib=tetra_edges(n);rows=[]
for t in [.05,.1,.15,.2,.25,.35,.5,.65,.8]:
 Y=a['field']+t*(b['field']-a['field']);assert np.array_equal(Y[pin],a['field'][pin]);M=J(Y,ia,ib,h);q=met(M);Z=T.T@M;q['monoBad']=int((np.linalg.eigvalsh((Z+Z.transpose(0,2,1))*.5)[:,0]<.012).sum());label=f'deltpost-a135-h12-blend{t:g}-1900';ok=not(q['badTets']or q['monoBad']);rows.append(dict(tag=label,blend=t,metrics=q,feasible=ok))
 if ok:np.savez_compressed(D/(label+'.npz'),field=Y,**{k:a[k]for k in a.files if k!='field'})
 print(label,q['badTets'],q['monoBad'],flush=True)
(R/'deltpost135-blend1900.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
