from pathlib import Path as P
import json,hashlib,shutil,sys
O=P('/tmp/surface-visual1130');O.mkdir(exist_ok=True)
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
F=next(x.parent for x in P('/tmp/field1030').rglob('receipt.json'));G=next(x.parent for x in P('/tmp/flow1100').rglob('receipt.json'));N=P('research')
fr=json.load(open(F/'receipt.json'));fl=json.load(open(G/'receipt.json'));nr=json.load(open(N/'v077-20261229-1130-surface-smooth-render-inputs.json'))
payload={}
def put(key,d,f):
 p=d/f['file'];assert H(p)==f['sha256'];q=O/p.name
 if not q.exists():shutil.copyfile(p,q)
 assert H(q)==f['sha256'];payload[key]={'file':q.name,'sha256':f['sha256']}
for r in fr['rows']:
 for k in ('stock','dqs-soft-origin3'):put(k+'/'+r['muscle'],F,r['surface'][k])
clav=next(r for r in fr['rows']if r['muscle']=='v60PecClav')['surface']['stock']
for row in fl['rows']:
 if row['name']!='dist2soft1p5':continue
 put('dist2soft1p5/v60PecClav',F,clav)
 for z in row['sets']:
  if not z['raw']:put('dist2soft1p5/'+z['id'],G,z)
for row in nr['rows']:
 if row['name']!='surfaceSmooth':continue
 put('surfaceSmooth/v60PecClav',F,clav)
 for z in row['sets']:
  if not z['raw']:put('surfaceSmooth/'+z['id'],N,z)
assert len(payload)==12
(O/'payload.json').write_text(json.dumps({'pose':fr['pose'],'payload':payload}))
