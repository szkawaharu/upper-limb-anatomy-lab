"""Recover exact final research guard pose data and export eight eligible
native poses. This is not an application patch or lower-angle join."""
import numpy as np,json,hashlib
from pathlib import Path as P
H=lambda b:hashlib.sha256(b).hexdigest()
p=P('/tmp/dual-trap0500/native-trap-p90-87-90-exact.npz');r=P('/tmp/ramp-lattice0500.npz');q=P('research/20261230-0600/guard-final-delta0600.npz')
assert H(r.read_bytes())=='422793bec4baebbbe17cafb48b20bdbb4d3e1e2ae2982c2a8db17148b4ec61ee'
a=np.load(p);b=np.load(r);z=np.load(q);A=a['anglesDeg'];B=a['nodesWorldFloat32'];assert np.array_equal(A,b['angles'])and np.array_equal(A,z['angles']);assert str(z['candidateSHA'])=='a546bb31d57f38be3c4e8f77556e394b82c88638e2a2bc764cc631350704e1bd'
C=a['classes'];R=B.copy();R[:,b['index']]=b['position'];I=z['baseIndices'];ids=z['index'];assert not C[ids].any()and np.isin(ids,I).all();V=R[:,I].copy();j=np.searchsorted(I,ids);V.view('<u4')[:,j]^=z['xor'];assert [H(x.tobytes())for x in V]==list(z['frameSHA']);Z=R.copy();Z[:,I]=V;assert np.array_equal(Z[:,C!=0],B[:,C!=0])and np.array_equal(Z[-1],R[-1]);O=P('/tmp/final-guard0600');O.mkdir(exist_ok=True)
rows=[];baseDir=p.parent;bm=json.load(open(baseDir/'trap-manifest.json'));old={r['angle']:r for r in bm['rows']}
for e in [87,87.5,88,88.5,89,89.5,89.96875,90]:
 i=np.searchsorted(A,e);assert A[i]==e
 rb=B[i].tobytes();fb=f'trap-{e:.8g}.f32';(baseDir/fb).write_bytes(rb)
 if e in old:assert old[e]['sha']==H(rb)
 else:old[e]={'angle':e,'sha':H(rb),'bytes':len(rb)}
 raw=Z[i].tobytes();f=f'corrected-{e:.8g}.f32';(O/f).write_bytes(raw);rows.append({'angle':e,'file':f,'sha':H(raw),'baseSHA':H(rb),'relativeSHA':H(R[i].tobytes())})
bm['rows']=sorted(old.values(),key=lambda r:r['angle']);(baseDir/'trap-manifest.json').write_text(json.dumps(bm,indent=2));(O/'corrected-manifest.json').write_text(json.dumps({'scope':'exact final guard discrete research only; 87 join unresolved','sourceSHA':str(z['sourceSHA']),'candidateSHA':str(z['candidateSHA']),'rows':rows},indent=2))
print('exact guard frames',len(rows),'90 exact relative',rows[-1]['sha']==rows[-1]['relativeSHA'])
