from pathlib import Path as P
import numpy as np,json,hashlib
H=lambda b:hashlib.sha256(b).hexdigest()
p=P('/tmp/ramp-lattice0500.npz');assert hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()=='422793bec4baebbbe17cafb48b20bdbb4d3e1e2ae2982c2a8db17148b4ec61ee'
z=np.load(p);b=np.load('/tmp/dual-trap0500/native-trap-p90-87-90-exact.npz');A=z['angles'];assert np.array_equal(A,b['anglesDeg']);B=b['nodesWorldFloat32'];I=z['index'];assert not b['classes'][I].any();V=z['position'];O=P('/tmp/corrected0530');O.mkdir(exist_ok=True)
rows=[]
for e in [87,87.5,88,88.5,89,89.5,90]:
 i=np.searchsorted(A,e);y=B[i].copy();y[I]=V[i];assert np.array_equal(y[b['classes']!=0],B[i,b['classes']!=0]);raw=y.tobytes();f=f'corrected-{e:g}.f32';(O/f).write_bytes(raw);rows.append({'angle':e,'file':f,'sha':H(raw),'baseSHA':H(B[i].tobytes())})
assert rows[0]['sha']==rows[0]['baseSHA']
(O/'corrected-manifest.json').write_text(json.dumps({'scope':'exact screened research candidate, nonrelease','sourceSHA':str(z['sourceSHA']),'candidateSHA':hashlib.file_digest(open(p,'rb'),'sha256').hexdigest(),'rows':rows}))
