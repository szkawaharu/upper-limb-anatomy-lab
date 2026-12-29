"""Exact source and candidate reconstruction for actual trap-only native
85–90 same-body diagnostic. Other muscles stay on original stock moving
path. This deliberately does not claim lower native lat integration."""
import numpy as np,json,hashlib
from pathlib import Path as P
H=lambda b:hashlib.sha256(b).hexdigest()
D=P('research/20261230-0630');O=P('/tmp/dual-trap0500');out=P('/tmp/lower-guard0630');out.mkdir(exist_ok=True)
p=np.load('/tmp/native85-87-0630.npz');a=np.load(O/'native-trap-p90-87-90-exact.npz');B=p['nodesWorldFloat32'];C=a['nodesWorldFloat32'];assert np.array_equal(B[-1],C[0])and all(np.array_equal(p[k],a[k])for k in ['rest','sourceFaces','classes'])
ld=np.load(D/'lower-opt-delta0630.npz');assert str(ld['candidateSHA'])=='b8de2c44ad8c0093d676f69e1de60cef1dee1b6b808993cec551270362be3ead';V=B[:,ld['baseIndices']].copy();V.view('<u4')[:,np.searchsorted(ld['baseIndices'],ld['index'])]^=ld['xor'];assert [H(v.tobytes())for v in V]==list(ld['frameSHA']);lower=B.copy();lower[:,ld['baseIndices']]=V
r=np.load('/tmp/ramp-lattice0500.npz');d=np.load('research/20261230-0600/guard-final-delta0600.npz');hi=C.copy();hi[:,r['index']]=r['position'];v=hi[:,d['baseIndices']].copy();v.view('<u4')[:,np.searchsorted(d['baseIndices'],d['index'])]^=d['xor'];assert [H(x.tobytes())for x in v]==list(d['frameSHA']);hi[:,d['baseIndices']]=v;assert np.array_equal(lower[-1],hi[0])
A=np.r_[p['anglesDeg'],a['anglesDeg'][1:]];Z=np.concatenate([lower,hi[1:]]);B0=np.concatenate([B,C[1:]]);assert len(A)==161 and np.array_equal(Z[:,p['classes']!=0],B0[:,p['classes']!=0])
rows=[];baseRows=[]
for e in [85,86,86.5,86.96875,87,87.03125,88,90]:
 i=np.searchsorted(A,e);assert A[i]==e
 b=B0[i].tobytes();name=f'trap-{e:.8g}.f32';(O/name).write_bytes(b);baseRows.append({'angle':e,'sha':H(b),'bytes':len(b)})
 v=Z[i].tobytes();f=f'corrected-{e:.8g}.f32';(out/f).write_bytes(v);rows.append({'angle':e,'file':f,'sha':H(v),'baseSHA':H(b)})
m=json.load(open(O/'trap-manifest.json'));m['rows']=baseRows;(O/'trap-manifest.json').write_text(json.dumps(m,indent=2));(out/'corrected-manifest.json').write_text(json.dumps({'scope':__doc__,'lowerCandidateSHA':str(ld['candidateSHA']),'highCandidateSHA':str(d['candidateSHA']),'join87SHA':H(lower[-1].tobytes()),'rows':rows},indent=2));print('exact 85–90 same topology and 87 join payloads',len(A),len(rows))
