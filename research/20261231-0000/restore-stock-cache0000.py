"""Restore an expiring cache of exact previously verified CPU stock arrays.
Require committed receipt SHA, complete archive/parts/file hashes, actual rig
and historical source identities. Recompute if unavailable; no publication."""
from pathlib import Path
import hashlib,json,gzip,zipfile,io,sys
D=Path(sys.argv[1]);q=json.load(open(D/'stock-cache0000.json'));H=lambda b:hashlib.sha256(b).hexdigest();R=Path('/tmp/stock-native2330-merge');R.mkdir(exist_ok=True);oldp=Path('work0700/repo/research/20261230-2330/stock-next-receipt2330.json.gz');assert H(oldp.read_bytes())==q['sourceProofSHA'];old=json.load(gzip.open(oldp));ps=[]
for r in q['parts']:
 p=D/r['file'];b=p.read_bytes();assert len(b)==r['bytes']and H(b)==r['sha256'];ps.append(b)
b=b''.join(ps);assert len(b)==q['bytes']and H(b)==q['archiveSHA']
with zipfile.ZipFile(io.BytesIO(b))as z:
 assert z.testzip()is None and len(z.namelist())==len(q['files']);r=json.loads(z.read('receipt.json'));assert r['allPassed'] and not r['failures']and r['source']==old['source'];assert r['poses']==old['poses'];names={'receipt.json':H(z.read('receipt.json'))}
 for s in r['source']:
  for p in s['files'].values():names['reference/'+p['name']]=p['sha']
 for p0 in r['poses']:
  for p in p0['files'].values():names[p['name']]=p['sha']
 assert set(names)=={x['file']for x in q['files']}
 for x in q['files']:
  p=Path(x['file']);assert not p.is_absolute()and '..' not in p.parts;raw=z.read(x['file']);assert H(raw)==x['sha256']==names[x['file']]and len(raw)==x['bytes'];d=R/p;d.parent.mkdir(exist_ok=True,parents=True)
  if d.exists():assert H(d.read_bytes())==x['sha256'],d
  else:d.write_bytes(raw)
print('Verified immutable stock cache restored',len(names),q['archiveSHA'])
