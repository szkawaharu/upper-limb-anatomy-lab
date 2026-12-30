"""Merge actual sampled WebKit rig and exact independently replayed stock
poses. Check all shared source and old poses byte for byte before adding
new data, no old data overwritten."""
from pathlib import Path
import json,hashlib,gzip
D=Path('work2200rig');G=Path('work2200advance');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(D/'receipt.json'));assert r['complete'] and not r['errors'] and not r['releaseReady'];assert len(r['rows'])==10 and len(r['returns'])==5 and len(r['independent'])==4 and all(q['bitwiseExact'] for k in ['anchorComparisons','returnComparisons'] for q in r[k]) and all(q['bitwiseExact']for q in r['independent'] if 'bitwiseExact'in q)
old=json.load(open('work2100advance/rig-merged2100.json'));new={str(float(x['requested'])).removesuffix('.0'):x['bones']for x in r['rows']};assert all(old[a]==v for a,v in new.items()if a in old)
(G/'rig-merged2200.json').write_text(json.dumps({**old,**new},indent=2))
if not Path('/tmp/stock-native2200-middle/receipt.json').exists():raise SystemExit(0)
A=Path('/tmp/stock-native2100-merge');B=Path('/tmp/stock-native2200-middle');O=Path('/tmp/stock-native2200-merge');O.mkdir(exist_ok=True);Aq=json.load(open(A/'receipt.json'));Bq=json.load(open(B/'receipt.json'));assert Aq['allPassed']and Bq['allPassed']and Bq['source']==Aq['source']
# Confirm byte identities for every source entry and every replayed anchor.
for s in Aq['source']:
 for f in s['files'].values():
  aa=(A/'reference'/f['name']).read_bytes();bb=(B/'reference'/f['name']).read_bytes();assert H(aa)==H(bb)==f['sha']
(O/'reference').symlink_to((A/'reference').resolve(),target_is_directory=True) if not (O/'reference').exists() else None
poses={p['angle']:p for p in Aq['poses']};overlap=[]
for p in Bq['poses']:
 a=p['angle']
 if a in poses:
  q=poses[a];assert p['files']==q['files'] and p['meta']==q['meta'];overlap.append(a)
 else:poses[a]=p
for a,p in poses.items():
 for f in p['files'].values():
  q=A/f['name'] if (A/f['name']).exists()else B/f['name'];assert H(q.read_bytes())==f['sha']
  t=O/f['name']
  if not t.exists():t.symlink_to(q.resolve())
  else:assert H(t.read_bytes())==f['sha']
out={**Aq,'scope':'Old exact source/stock replay plus newly measured actual WebKit pose stock arrays; same native source, no corrected geometry claim.','poses':[poses[k]for k in sorted(poses)],'releaseReady':False};(O/'receipt.json').write_text(json.dumps(out,indent=2));(D/'stock-merged-receipt2200.json.gz').write_bytes(gzip.compress((O/'receipt.json').read_bytes(),mtime=0));(D/'stock-middle-receipt2200.json.gz').write_bytes(gzip.compress((B/'receipt.json').read_bytes(),mtime=0));print('rig stock anchors',overlap,'actual poses',len(poses),'source',len(out['source']))
