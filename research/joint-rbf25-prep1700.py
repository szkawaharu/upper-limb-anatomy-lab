import numpy as np, json, hashlib,io
from pathlib import Path as P
H=lambda b:hashlib.sha256(b).hexdigest()
root=P('research/20261229-1700');parts=sorted(root.glob('joint-rbf25.npz.part*'));assert len(parts)==7
raw=b''.join(x.read_bytes()for x in parts);assert len(raw)==3321789 and H(raw)=='151b83c9f2bc8839832487414c0de3bc87e8c31e9c9da839e8aedc3d1fef82ad'
q=np.load(io.BytesIO(raw));src=P('research/20261229-1600/1330-p90-levator-fields.npz');assert H(src.read_bytes())=='dee2cd1397be0171f04046523baeca841cf828284e22000692f59e5603ce644e';o=np.load(src);assert np.array_equal(q['levRest'][:len(o['rest'])],o['rest']) and np.array_equal(q['levClasses'][:len(o['classes'])],o['classes'])
O=P('/tmp/jointvisual1700');O.mkdir(exist_ok=True);(O/'joint-rbf25.npz').write_bytes(raw)
rows=[]
for kind,ns,fs in [('trap','trap','trapFaces'),('lev','levator','levFaces')]:
 v=(q[ns]*.00555).astype('<f4');f=q[fs].astype('<u4');assert f.max()<len(v)
 vn=kind+'-joint90.f32';fn=kind+'-joint90.u32';(O/vn).write_bytes(v.tobytes());(O/fn).write_bytes(f.tobytes())
 rows.append({'kind':kind,'vertices':len(v),'faces':len(f),'v':vn,'f':fn,'vSHA':H(v.tobytes()),'fSHA':H(f.tobytes())})
(O/'receipt.json').write_text(json.dumps(rows));print('JOINT1700_INPUT',json.dumps(rows),flush=True)
