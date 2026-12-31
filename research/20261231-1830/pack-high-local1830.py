"""Lossless bounded node patches from verified deterministic high middle
H4 warm seed. Exact binary64 field/hash validation on restore."""
from pathlib import Path
import numpy as np,hashlib,sys,json
D=Path('../grid1400');R=Path('research/20261231-1830');H=lambda b:hashlib.sha256(b).hexdigest()
cmd,seed,tag=sys.argv[1:4];base=np.load(D/(seed+'.npz'));dst=R/(tag+'-delta1830.npz');meta=R/(tag+'-recovery1830.json')
if cmd=='pack':
 t=np.load(D/(tag+'.npz'));keys=['lo','n','step','referenceRotation','pinScapula'];assert all(np.array_equal(t[k],base[k])for k in keys);A=base['field'];B=t['field'];ids=np.flatnonzero(np.any(A!=B,axis=1));assert not np.isin(ids,base['pinScapula']).any();np.savez_compressed(dst,ids=ids,values=B[ids]);o=dict(seed=seed,tag=tag,seedFieldSHA=H(A.tobytes()),newFieldSHA=H(B.tobytes()),patchSHA=H(dst.read_bytes()),nodes=len(ids));meta.write_text(json.dumps(o,indent=2));print(o)
else:
 assert cmd=='restore';q=json.load(open(meta));assert H(base['field'].tobytes())==q['seedFieldSHA']and H(dst.read_bytes())==q['patchSHA'];A=base['field'].copy();z=np.load(dst);assert not np.isin(z['ids'],base['pinScapula']).any();A[z['ids']]=z['values'];assert H(A.tobytes())==q['newFieldSHA'];x={k:base[k]for k in base.files if k!='field'};np.savez_compressed(D/(tag+'.npz'),field=A,**x);print('restored exact',q['newFieldSHA'])
