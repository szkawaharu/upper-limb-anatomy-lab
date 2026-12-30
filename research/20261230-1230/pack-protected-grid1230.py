"""Durable exact binary64 grid and sparse Float32 source deltas."""
from pathlib import Path
import numpy as np,json,hashlib,zipfile,io
D=Path('work1230/results');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));r=m['files']['sourceFloat32'];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];X=np.frombuffer(b,r['dtype']).reshape(r['shape']);U=X.view('<u4');F=rd=None
rows=[];bundle=D/'protected-map-recovery1230.zip'
with zipfile.ZipFile(bundle,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for mode in ['fixed','slide']:
  p=D/f'constrained-neighbor-{mode}-8-0.2-300-0.49-0.171200.npz';q=np.load(p);v=q['position'];V=v.view('<u4');ix=np.flatnonzero(np.any(V!=U,axis=1)).astype('<u4');xor=V[ix]^U[ix];out=io.BytesIO();np.savez_compressed(out,origin=q['origin'],step=q['step'],mapped=q['mapped'],sourceShape=q['sourceShape'],sourceSHA=q['sourceSHA'],index=ix,xor=xor);b1=out.getvalue();fn=f'protected-{mode}-1230.npz';z.writestr(fn,b1);a=U.copy();a[ix]^=xor;assert np.array_equal(a,V)
  row={'mode':mode,'file':fn,'sha256':H(b1),'mappedSHA':H(q['mapped'].tobytes()),'positionSHA':H(v.tobytes()),'changedVertices':len(ix),'stem':p.stem};rows.append(row)
b=bundle.read_bytes();parts=[]
for i,j in enumerate(range(0,len(b),295000)):
 p=D/f'protected-map-recovery1230.part{i:02d}';p.write_bytes(b[j:j+295000]);parts.append({'file':p.name,'bytes':p.stat().st_size,'sha256':H(p.read_bytes())})
q={'scope':__doc__,'sourceSHA':r['sha256'],'archiveSHA':H(b),'bytes':len(b),'parts':parts,'rows':rows,'releaseReady':False}
with zipfile.ZipFile(bundle)as z:
 assert z.testzip()is None
 for r in rows:assert H(z.read(r['file']))==r['sha256']
(D/'protected-map-recovery1230.json').write_text(json.dumps(q,indent=2));print(q)
