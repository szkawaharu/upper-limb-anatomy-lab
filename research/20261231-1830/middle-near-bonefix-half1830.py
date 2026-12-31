from pathlib import Path
import numpy as np,hashlib,json
D=Path('../grid1400');s='middle-high-a135-h4-1830-nestedguard-localbone1830-dense2-near1830';t=s+'-bonefix1830';a=np.load(D/(s+'.npz'));b=np.load(D/(t+'.npz'));assert all(np.array_equal(a[k],b[k])for k in ['lo','n','step','referenceRotation','pinScapula'])
Y=a['field']+.5*(b['field']-a['field']);assert np.array_equal(Y[a['pinScapula']],a['field'][a['pinScapula']])
np.savez_compressed(D/(t+'-half.npz'),field=Y,**{k:a[k]for k in a.files if k!='field'});print('half SHA',hashlib.sha256(Y.tobytes()).hexdigest())
