from pathlib import Path as P
import json,hashlib,shutil
O=P('/tmp/flow-visual1100');O.mkdir(exist_ok=True)
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
F=P('/tmp/field1030');F=next(x.parent for x in F.rglob('receipt.json'));G=P('/tmp/flow1100');G=next(x.parent for x in G.rglob('receipt.json'));fr=json.load(open(F/'receipt.json'));fl=json.load(open(G/'receipt.json'))
payload={}
def put(key,d,f):
 p=d/f['file'];assert H(p)==f['sha256'];q=O/p.name
 if not q.exists():shutil.copyfile(p,q)
 assert H(q)==f['sha256'];payload[key]={'file':q.name,'sha256':f['sha256']}
for r in fr['rows']:put('stock/'+r['muscle'],F,r['surface']['stock'])
clav=next(r for r in fr['rows']if r['muscle']=='v60PecClav')['surface']['stock']
for row in fl['rows']:
 tag=row['name']
 put(tag+'/v60PecClav',F,clav)
 for z in row['sets']:
  if not z['raw']:put(tag+'/'+z['id'],G,z)
assert len(payload)==15
(O/'payload.json').write_text(json.dumps({'pose':fr['pose'],'payload':payload}))
