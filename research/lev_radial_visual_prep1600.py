import numpy as np,json,hashlib
from pathlib import Path as P
H=lambda x:hashlib.sha256(x).hexdigest()
z=P('research/20261229-1600/1330-p90-levator-fields.npz');assert H(z.read_bytes())=='dee2cd1397be0171f04046523baeca841cf828284e22000692f59e5603ce644e';orig=np.load(z)
p=P('research/20261229-1600/levator90-radial-refined.npz');assert H(p.read_bytes())=='ea968a05ce3c3e3c7e3f8e34d4644e7a997ed9796cdf3b676657a9bc044684c2';q=np.load(p);assert np.array_equal(q['sourceMm'][:len(orig['rest'])],orig['rest']) and np.array_equal(q['classes'][:len(orig['classes'])],orig['classes'])
V=(q['positionsMm']*.00555).astype('<f4');F=q['faces'].astype('<u4')
O=P('/tmp/levvisual1600');O.mkdir(exist_ok=True);(O/'lev90.f32').write_bytes(V.tobytes());(O/'lev90.u32').write_bytes(F.tobytes());info={'kind':'lev','vertices':len(V),'faces':len(F),'v':'lev90.f32','f':'lev90.u32','vSHA':H(V.tobytes()),'fSHA':H(F.tobytes()),'sourceSha256':H(z.read_bytes()),'candidateSha256':H(p.read_bytes()),'originalFixed':int((orig['classes']!=0).sum())};(O/'receipt.json').write_text(json.dumps(info));print('LEV1600_ACTUAL_INPUT',json.dumps(info),flush=True)
