from pathlib import Path as P
import numpy as np
import json,hashlib,shutil
O=P('/tmp/three-visual1400');O.mkdir(exist_ok=True)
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
B=next(x.parent for x in P('/tmp/bias1330').rglob('receipt.json'));bl=json.load(open(B/'receipt.json'))
for row in bl['rows']:
 for rec in row['sets']:
  if not rec['raw']:put('shapeBias/'+rec['id'],B,rec)
for row in fl['rows']:
 for z in row['sets']:
  if not z['raw']:put('threeSurface/'+z['id'],G,z)
assert len(payload)==12
(O/'payload.json').write_text(json.dumps({'pose':fr['pose'],'payload':payload}))