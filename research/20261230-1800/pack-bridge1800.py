"""Exact chosen 0.75 adaptive fields, including diagnostic before final
fine repair. Store owner reference values at original pins only. No
duplicative mesh geometry; source refinement recipes exact."""
from pathlib import Path
import numpy as np,json,hashlib,zstandard as zstd
D=Path('work1800bridge/pack');A=Path('work1800bridge');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'))
def rd(k):
 q=m['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
pins=rd('sourceIndex')[rd('pins')];X=rd('sourceFloat32');rows=[];last={};chunks=[]
for mode,tag in [('fixed','disjunctive'),('slide','disjunctive')]:
 for k in ['main','local','fine']:
  f=A/(f'{tag}-fine-{mode}-0.625.npz'if k=='fine'else f'{tag}-field-{mode}-0.625-{k}.npz');g=np.load(f);key='displacement'if k=='fine'else'mapped';v=np.ascontiguousarray(g[key],dtype='<f8').view('<u8').ravel();lk=(mode,k);prev=last.get(lk);chunks.append((v if prev is None else v^prev).tobytes());last[lk]=v.copy();row={'file':f.name,'mode':mode,'tag':tag,'block':k,'key':key,'sha256':H(v.tobytes()),'bytes':v.nbytes,'origin':g['origin'].tolist(),'step':float(g['step']),'shape':g['sourceShape'].tolist(),'xorPrevious':prev is not None}
  if k=='main':
   q=np.ascontiguousarray(g['position'][pins],dtype='<f4').view('<u4').ravel();lk=(mode,'owners');prev=last.get(lk);chunks.append((q if prev is None else q^prev).tobytes());last[lk]=q.copy();row.update(ownerSHA=H(q.tobytes()),ownerBytes=q.nbytes,ownerXorPrevious=prev is not None)
  rows.append(row)
raw=b''.join(chunks);b=zstd.ZstdCompressor(level=10).compress(raw);assert zstd.ZstdDecompressor().decompress(b)==raw;parts=[]
(D/'selected-bridge1800.zst').write_bytes(b)
for i in range(0,len(b),285000):
 p=D/f'selected-bridge1800.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
o={'scope':__doc__,'sourceSHA':H(X.tobytes()),'pinsSHA':H(pins.tobytes()),'rawSHA':H(raw),'archiveSHA':H(b),'bytes':len(b),'rawBytes':len(raw),'parts':parts,'rows':rows,'releaseReady':False};(D/'selected-bridge1800.json').write_text(json.dumps(o,indent=2));print(len(b),len(parts),H(b))
