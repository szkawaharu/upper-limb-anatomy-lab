"""Optional expiring exact CPU stock replay cache. Every source and pose
array SHA must match the prior verified receipt. Original pinned source and
recipe stay canonical. Cache only, no acceptance or release."""
from pathlib import Path
import hashlib,json,gzip,zipfile
R=Path('/tmp/stock-native2330-merge');D=Path('stock-cache0000');D.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();old=json.load(gzip.open('work0700/repo/research/20261230-2330/stock-next-receipt2330.json.gz'));new=json.load(open(R/'receipt.json'));assert new['allPassed']and not new['failures']and new['source']==old['source'];a={x['angle']:x for x in old['poses']};assert len(new['poses'])==len(a)==11;names={'receipt.json':None}
for s in new['source']:
 for p in s['files'].values():names['reference/'+p['name']]=p['sha']
for q in new['poses']:
 t=a[q['angle']];assert q['meta']==t['meta'] and q['files']==t['files']
 for p in q['files'].values():names[p['name']]=p['sha']
rows=[]
with zipfile.ZipFile(D/'stock-cache0000.zip','w',zipfile.ZIP_DEFLATED,compresslevel=6)as z:
 for n,sha in sorted(names.items()):
  p=Path(n);assert not p.is_absolute()and '..' not in p.parts;b=(R/p).read_bytes();assert sha is None or H(b)==sha;z.writestr(n,b);rows.append({'file':n,'bytes':len(b),'sha256':H(b)})
b=(D/'stock-cache0000.zip').read_bytes();parts=[]
for i in range(0,len(b),19000000):
 p=D/f'stock-cache0000.part{i//19000000:02d}';v=b[i:i+19000000];p.write_bytes(v);parts.append({'file':p.name,'bytes':len(v),'sha256':H(v)})
assert len(parts)<=4
with zipfile.ZipFile(D/'stock-cache0000.zip')as z:assert z.testzip()is None and all(H(z.read(q['file']))==q['sha256']for q in rows)
(D/'stock-cache0000.json').write_text(json.dumps({'scope':__doc__,'sourceProofSHA':H(Path('work0700/repo/research/20261230-2330/stock-next-receipt2330.json.gz').read_bytes()),'archiveSHA':H(b),'bytes':len(b),'files':rows,'parts':parts,'releaseReady':False},indent=2));print('stock exact cache',len(rows),len(b),len(parts),H(b))
