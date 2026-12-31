"""Backtrack from previously checked bone-safe source-owner field along
new screen direction after independent dense surface guard failed.
Every new interpolated candidate requires exact material/shape/contact
and full surface checks. Failed endpoint is never accepted."""
from pathlib import Path
import numpy as np,json,sys,hashlib
D=Path('../grid1400');P=Path('../grid1500/deltoid-raw');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();seed,failed,alpha=sys.argv[1:4];t=float(alpha);assert 0<t<1;a=np.load(D/(seed+'.npz'));b=np.load(D/(failed+'.npz'));keys=['lo','n','step','referenceRotation','pinHumerus','pinTrunk'];assert all(np.array_equal(a[k],b[k])for k in keys)
Y0=a['field'];Y1=b['field'];Y=Y0+t*(Y1-Y0);assert np.array_equal(Y[a['pinHumerus']],Y0[a['pinHumerus']]);tag=failed+'-backtrack'+str(round(100*t))
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);X=np.fromfile(P/'v60DeltPost-rest64.bin','<f8').reshape(-1,3)/S;j,w=weights(X,a['lo'],a['n'],float(a['step']));pos=(np.einsum('ij,ijk->ik',w,Y[j])*S).astype('<f4')
np.savez_compressed(D/(tag+'.npz'),lo=a['lo'],n=a['n'],step=a['step'],field=Y,referenceRotation=a['referenceRotation'],position=pos,pinHumerus=a['pinHumerus'],pinTrunk=a['pinTrunk'])
q=dict(seed=seed,failed=failed,alpha=t,tag=tag,fieldSHA=H(Y.tobytes()),positionSHA=H(pos.tobytes()),releaseReady=False);(D/(tag+'.json')).write_text(json.dumps(q,indent=2));print(q)
