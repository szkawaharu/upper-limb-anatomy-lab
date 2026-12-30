"""Restore omitted identical archive members by exact SHA, never delete or overwrite."""
from pathlib import Path
import hashlib,json,sys
root=Path(sys.argv[1]).resolve();r=json.load(open(root/'work2330archive/aliases2330.json'));H=lambda b:hashlib.sha256(b).hexdigest()
for q in r['aliases']:
 a=(root/q['source']).resolve();b=(root/q['target']).resolve();assert a.is_relative_to(root)and b.is_relative_to(root);raw=a.read_bytes();assert H(raw)==q['sha256']and len(raw)==q['bytes'];b.parent.mkdir(parents=True,exist_ok=True)
 if b.exists():assert H(b.read_bytes())==q['sha256']
 else:b.write_bytes(raw)
print('Verified restored identical aliases',len(r['aliases']))
