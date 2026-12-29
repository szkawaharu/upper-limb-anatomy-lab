from pathlib import Path as P
import numpy as np
import json,hashlib,shutil
O=P('/tmp/three-visual1300');O.mkdir(exist_ok=True)
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
F=next(x.parent for x in P('/tmp/field1030').rglob('receipt.json'));G=next(x.parent for x in P('/tmp/three1130').rglob('receipt.json'));N=P('research')
fr=json.load(open(F/'receipt.json'));fl=json.load(open(G/'receipt.json'))
payload={}
def put(key,d,f):
 p=d/f['file'];assert H(p)==f['sha256'];q=O/p.name
 if not q.exists():shutil.copyfile(p,q)
 assert H(q)==f['sha256'];payload[key]={'file':q.name,'sha256':f['sha256']}
for r in fr['rows']:
 for k in ('stock','dqs-soft-origin3'):put(k+'/'+r['muscle'],F,r['surface'][k])
B=next(x.parent for x in P('/tmp/blend1300').rglob('receipt.json'));bl=json.load(open(B/'receipt.json'));row=next(x for x in bl['rows']if x['radiusMm']==10.0)
for rec in row['files']:
 if '-common-' not in rec['name']:continue
 f=B/rec['name'];assert H(f)==rec['sha256'];id=rec['name'].split('-common-')[1].replace('.npz','')
 q=np.load(f);v=(q['positionsMm']*.00555).astype('<f4')
 p=O/('protect10-'+id+'.f32');p.write_bytes(v.tobytes());payload['protect10/'+id]={'file':p.name,'sha256':H(p)}
for row in fl['rows']:
 for z in row['sets']:
  if not z['raw']:put('threeSurface/'+z['id'],G,z)
assert len(payload)==12
(O/'payload.json').write_text(json.dumps({'pose':fr['pose'],'payload':payload}))
