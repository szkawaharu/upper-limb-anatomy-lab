"""Archive exact grid coefficients and original owner reference pins for
research candidates; no duplicative mesh arrays. All source subdivision
recipes and masks separately retained. Nonaccepted candidates labeled."""
from pathlib import Path
import numpy as np,json,hashlib,zstandard as zstd
D=Path('work1830archive');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();M=json.load(open(P/'manifest.json'))
def rd(k):
 q=M['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
pins=rd('sourceIndex')[rd('pins')];X=rd('sourceFloat32');rows=[];last={};chunks=[]
groups=[('sameSourceTransport','work1830fit','holdfit35',.8125,['main','local','fine']),('sameSourceRepairRejected','work1830fit','disjunctive',.8125,['main','local','fine']),('patch2','work1830patch2','disjunctive',.8125,['main','local','fine','trap']),('patch3','work1830patch3','disjunctive',.8125,['main','local','fine','trap'])]
for label,folder,tag,a,blocks in groups:
 for mode in ['fixed','slide']:
  for k in blocks:
   f=Path(folder)/(f'{tag}-field-{mode}-{a:g}-{k}.npz'if k in ('main','local')else f'{tag}-{k}-{mode}-{a:g}.npz');g=np.load(f);key='mapped'if k in ('main','local')else'displacement';v=np.ascontiguousarray(g[key],dtype='<f8').view('<u8').ravel();lk=(mode,k,v.size);prev=last.get(lk);chunks.append((v if prev is None else v^prev).tobytes());last[lk]=v.copy()
   row={'path':str(f),'label':label,'mode':mode,'angle':a,'block':k,'key':key,'sha256':H(v.tobytes()),'bytes':v.nbytes,'origin':g['origin'].tolist(),'step':float(g['step']),'shape':g['sourceShape'].tolist(),'xorPrevious':prev is not None,'xorKey':list(lk)}
   if k=='main':
    q=np.ascontiguousarray(g['position'][pins],dtype='<f4').view('<u4').ravel();lk=(mode,'owners',q.size);prev=last.get(lk);chunks.append((q if prev is None else q^prev).tobytes());last[lk]=q.copy();row.update(ownerSHA=H(q.tobytes()),ownerBytes=q.nbytes,ownerXorPrevious=prev is not None,ownerXorKey=list(lk))
   rows.append(row)
raw=b''.join(chunks);b=zstd.ZstdCompressor(level=10).compress(raw);assert zstd.ZstdDecompressor().decompress(b)==raw;parts=[]
for i in range(0,len(b),285000):
 p=D/f'transport-fields1830.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
o={'scope':__doc__,'sourceSHA':H(X.tobytes()),'pinsSHA':H(pins.tobytes()),'rawSHA':H(raw),'archiveSHA':H(b),'bytes':len(b),'rawBytes':len(raw),'parts':parts,'rows':rows,'releaseReady':False};(D/'transport-fields1830.json').write_text(json.dumps(o,indent=2));print(len(b),len(parts),H(b))
