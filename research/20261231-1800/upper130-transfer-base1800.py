"""Separate 130-degree source-bound H6 patch candidate using same local
cube/source geometry and smooth-scaled previously checked 132 free-node
delta. Preserve owner supports and exact parent boundary; independent
post gates; no path or clinical assertion."""
from pathlib import Path
s=Path('research/20261231-1800/upper132-local-base1800.py').read_text().replace('trap-intermediate-132-1500','trap-intermediate-130-1500').replace("tag='upper132-local-h6-1800'","tag='upper130-local-h6-1800'").replace('upper132-local-h6-base-rational1800','upper130-local-h6-base-rational1800').replace('upper132-local-h6-base-receipt1800','upper130-local-h6-base-receipt1800')
exec(compile(s,'upper130-transfer-base','exec'))
from pathlib import Path
import numpy as np,json,hashlib
G=Path('../grid1800');a=np.load(G/'upper130-local-h6-1800.npz');b=np.load(G/'upper132-local-h6-1800-bonecontact1800.npz');assert np.array_equal(a['fixed'],b['fixed'])and np.array_equal(a['free'],b['free'])and np.array_equal(a['lo'],b['lo'])and np.array_equal(a['n'],b['n'])
f=(130-120)/(132-120);f=f*f*(3-2*f);Y=a['field']+(b['field']-b['base'])*f;assert np.array_equal(Y[a['fixed']],a['field'][a['fixed']]);q={k:a[k]for k in a.files if k!='field'};np.savez_compressed(G/'upper130-local-h6-transfer1800.npz',field=Y,**q)
print('130 transfer amplitude',f,'field SHA',hashlib.sha256(Y.tobytes()).hexdigest())
