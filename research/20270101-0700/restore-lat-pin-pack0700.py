"""Restore only five immutable source / pin arrays required by component
and common material solvers from durable original source and support
files, verifying exact original runtime manifest digests. Other runtime
arrays are intentionally NOT created; not a runtime payload."""
import numpy as np,json,hashlib,sys
from pathlib import Path
P=Path(sys.argv[1]if len(sys.argv)>1 else '/tmp/native-lat-field0200');P.mkdir(exist_ok=True,parents=True)
R=Path('research');H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(R/'20261230-0200/native-field-manifest0200.json'));p=R/'20261229-2330/native-lat-source2330.npz';s=json.load(open(R/'20261229-2330/native-source-supports2330.json'));assert H(p.read_bytes())==s['sourceArchiveSHA'];z=np.load(p)
keys=[0,7,8,9];g=[np.flatnonzero(z['labels']==k)for k in keys];idx=np.concatenate(g)
pin=np.concatenate([np.array(s['sheet'][str(k)]['fixed'],dtype='int64')+sum(len(a)for a in g[:j])for j,k in enumerate(keys)]);owners=np.concatenate([s['sheet'][str(k)]['owners']for k in keys])
for k,v in [('sourceFloat32',z['X']*.00555),('faces',z['F']),('sourceIndex',idx),('pins',pin),('owners',owners)]:
 q=m['files'][k];a=np.asarray(v,dtype=q['dtype']);b=a.tobytes();assert H(b)==q['sha256'] and list(a.shape)==q['shape'];(P/q['file']).write_bytes(b);print(k,a.shape,H(b))
(P/'manifest.json').write_text(json.dumps(m))
