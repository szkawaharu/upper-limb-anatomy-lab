"""Restore exact serratus source and displayed Float32 candidate for static
research-only actual WebKit drawing. Verify original source/pin identity."""
from pathlib import Path
import numpy as np,hashlib,json
H=lambda b:hashlib.sha256(b).hexdigest()
P=Path('research/20261229-1830/serratus-contact90-recovery1830.npz');assert H(P.read_bytes())=='7cabffbdc839ae08018cf1a486fa5c6b53a8a112a90a1b69c48e4604cee2a9ca'
src=Path('research/20261229-1730/serratus-exact-restore-native1730.npz');assert H(src.read_bytes())=='4d36ba3b97c5760de884b27aaf8b85a8c66dd54b2b9007c4b6558827fda44d7f'
q=np.load(src);v=np.load(P)['positionsF32'];f=q['faces'].astype('<u4');x=q['restF32'];c=q['classes']
assert H(v.tobytes())=='1633fa51fe1907eb4e9140fb6264bad802ceb7dac6731b7bd00683a52454f1b2'
assert H(f.tobytes())=='a775c29c61e0d7bb31ec206e9652b20a9be2bacc5b84fa36440b25ecd465761c'
assert len(v)==30138 and len(f)==60276 and (c!=0).sum()==1675
assert np.array_equal(x[c==1],v[c==1])
# Quaternion rigid motion with exact archived scapula pose; actual F32 display threshold.
qq=np.array([.19792590446485556,.1181290298639793,.16511563265140417,.9589617805206267]);t=np.array([.685428549545899,1.9059379469550493,.18711115088054547]);rest=np.array([.7390595895000001,1.790368874,.134615219])
p=x[c==2].astype(float)-rest;rot=p+2*np.cross(qq[:3],np.cross(qq[:3],p)+qq[3]*p);err=float(np.linalg.norm(v[c==2].astype(float)-(rot+t),axis=1).max()/.00555);assert err<.00003,err
O=Path('/tmp/serrvisual1900');O.mkdir(exist_ok=True);(O/'serr90.f32').write_bytes(v.tobytes());(O/'serr90.u32').write_bytes(f.tobytes())
r={'kind':'serr','vertices':len(v),'faces':len(f),'v':'serr90.f32','f':'serr90.u32','vSHA':H(v.tobytes()),'fSHA':H(f.tobytes()),'sourceSHA':H(src.read_bytes()),'candidateSHA':H(P.read_bytes()),'trunkExactCount':int((c==1).sum()),'scapulaPinCount':int((c==2).sum()),'scapulaMaxErrorMm':err}
(O/'receipt.json').write_text(json.dumps(r));print('SERR1900_VISUAL_INPUT',json.dumps(r),flush=True)
