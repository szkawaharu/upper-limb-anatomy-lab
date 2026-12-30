"""Research-only proof receipts and exact sparse correction arrays.
Stored fields in fields2200; separate repaired slide main stored here.
No source/recovery deletion, no publication or clinical claim."""
from pathlib import Path
import json,hashlib,zipfile
D=Path('work2200archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set();excluded=[]
def add(pat,unlimited=False):
 for p in Path('.').glob(pat):
  if not p.is_file()or p.is_symlink():continue
  if unlimited or p.stat().st_size<950000:files.add(p)
  else:excluded.append({'file':str(p),'bytes':p.stat().st_size,'sha256':H(p.read_bytes()),'scope':'regenerable from archived fields/source/patch'})
for d in ['work2200advance','work2200seedtools','work2200next','work2200bonefix','work2200alt1_171875','work2200hold1_171875']+[f'work2200a{a.replace(".","_")}'for a in ['1.140625','1.15625','1.171875']]+[f'work2200seed{a.replace(".","_")}'for a in ['1.140625','1.15625','1.171875']]:
 for p in ['*.py','*.sh','*.json','vertex-delta-*.npz','additional-delta-*.npz','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','independent-pose-*/*split.json','bone-cache-*/receipt.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','bridge-pose-*/*split.json','holdfit35-pose-*/*split.json','minslack-pose-*/*split.json','bonefix-pose-*/*split.json','actual-correspondence-*.json.gz']:
  add(d+'/'+p)
# Keep separate main repair field byte-for-byte. Other fields are exact unchanged minslack references in fields2200.
add('work2200bonefix/bonefix-field-slide-1.21875-main.npz',True)
for d in ['work2200ideal','work2200bump']:
 for p in ['*.py','*.sh','*.json','combined-bump-*.npz','a-*/*.json','a-*/vertex-delta-*.npz','a-*/pair-constraints-*.npz','idealowner-pose-*/*split.json','bump-pose-*/*split.json','bump-pose-*/compact-common-metrics1200.json','idealowner-pose-*/compact-common-metrics1200.json']:add(d+'/'+p)
for p in ['*.json','*.py']:add('work2200interp/'+p)
add('work2130storage/duplicate-manifest2130.json')
rows=[]
with zipfile.ZipFile(D/'results2200.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for f in sorted(files):
  raw=f.read_bytes()
  if f.suffix=='.json':
   try:json.loads(raw)
   except Exception:continue
  z.writestr(str(f),raw);rows.append({'file':str(f),'sha256':H(raw),'bytes':len(raw)})
b=(D/'results2200.zip').read_bytes();parts=[]
for p in D.glob('results2200.part*'):p.unlink()
for i in range(0,len(b),285000):
 p=D/f'results2200.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'results2200.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'results2200.json').write_text(json.dumps({'scope':__doc__,'zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'excludedRegenerable':excluded,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
