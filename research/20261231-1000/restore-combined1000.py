"""Reassemble original-index source geometry from exact selected chart
fields. Original tiny components unchanged for diagnostics only."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('research/20261231-1000');R=Path('../grid1000');P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest();r=M['files']['sourceFloat32'];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];X=np.frombuffer(b,r['dtype']).reshape(r['shape'])
for name,tag in [('selected90-component-material1000.json','combined90'),('contact-selected90-material1000.json','contact-combined90'),('guarded-selected90-material1000.json','guarded-combined90')]:
 for q in json.load(open(D/name))['rows']:
  Z=X.copy()
  for r in q['fields']:
   p=R/r['file'];assert H(p.read_bytes())==r['fileSHA'];v=np.load(p);assert H(v['field'].tobytes())==r['fieldSHA'];Z[v['sourceIndices']]=v['position']
  assert H(Z.tobytes())==q['combinedPositionSHA'];Z.tofile(R/f'{tag}-{q["mode"]}.f32');print(tag,q['mode'],'exact')
