"""Lossless reconstruction of exact 1.1875 measured sample field and
complete sample certificates, plus common-bump diagnostic. Prior source/
chart and unaccepted 1.25 fields remain separate. No release claim."""
from pathlib import Path
import hashlib,json,zipfile
D=Path('work2130archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set()
def add(pat,unlimited=False):
 for p in Path('.').glob(pat):
  if p.is_file()and not p.is_symlink() and (unlimited or p.stat().st_size<950000):files.add(p)
for p in ['*.py','*.sh','*.json','vertex-delta-*.npz','minslack-*.npz','harmonic-*.npz','holdfit35-*.npz','strict/*.json','strict/vertex-delta-*.npz','independent-pose-*/*split.json','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','bone-cache-*/receipt.json']:
 add('work2130higher/'+p,unlimited=p in ['minslack-*.npz'])
for p in ['*.py','*.sh','*.json','combined-bump-*.npz','a-*/*.json','a-*/vertex-delta-*.npz','a-*/pair-constraints-*.npz','bump-*-neighbors.json','bump-pose-*/*split.json','bump-pose-*/compact-common-metrics1200.json']:add('work2130bump/'+p)
for p in ['*.py','*.json','vertex-delta-*.npz','bonefix-*.npz','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','bone-cache-*/receipt.json']:add('work2130bonefix/'+p,unlimited=p=='bonefix-*.npz')
for p in ['*.json','*.py']:add('work2130storage/'+p)
rows=[]
with zipfile.ZipFile(D/'higher2130.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for f in sorted(files):
  raw=f.read_bytes()
  if f.suffix=='.json':
   try:json.loads(raw)
   except Exception:continue
  z.writestr(str(f),raw);rows.append({'file':str(f),'sha256':H(raw),'bytes':len(raw)})
b=(D/'higher2130.zip').read_bytes();parts=[]
for f in D.glob('higher2130.part*'):f.unlink()
for i in range(0,len(b),285000):
 f=D/f'higher2130.part{i//285000:02d}';q=b[i:i+285000];f.write_bytes(q);parts.append({'file':f.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'higher2130.zip')as z:assert not z.testzip() and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'higher2130.json').write_text(json.dumps({'scope':__doc__,'zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
