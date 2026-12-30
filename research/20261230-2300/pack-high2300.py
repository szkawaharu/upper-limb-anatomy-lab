from pathlib import Path
import json,hashlib,zipfile
D=Path('work2300archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set()
for dn in ['work2300fit','work2300fitseed','work2300fitalt','work2230a1_234375','work2300higher','work2300transport','work2300height1_5','work2300height4_5','work2300linf-fit','work2300linf-transport','work2300renderhigh']:
 for pat in ['*.py','*.sh','*.mjs','*.pending','*.json','vertex-delta-*.npz','additional-delta-*.npz','minslack-*.npz','holdfit35-*.npz','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','independent-pose-*/*split.json','bone-cache-*/receipt.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','actual-correspondence-*.json.gz','strict/*.json','strict/vertex-delta-*.npz','*.log']:
  for p in Path(dn).glob(pat):
   if p.is_file() and p.stat().st_size<2000000 and 'possible' not in p.name and not p.name.endswith('witness.json.gz') or (p.is_file() and p.stat().st_size<950000 and ('nonshared-witness' in p.name or 'shared-witness' in p.name)):files.add(p)
# Only new or selected changed fields; held predictors exactly in previous archives.
files={p for p in files if not (p.is_symlink() and p.name.startswith('holdfit35-'))}
# Replace full NPZ fields with exact sparse scalar-value recovery, verified byte-identical.
sp=json.load(open(D/'sparse-field2300.json'));targets={q['target'] for q in sp['rows']};files={p for p in files if str(p) not in targets};files.update([D/'sparse-field2300.json',D/'sparse-field2300.py',D/'source-cache-delta2300.py',D/'source-cache-delta2300.npz',D/'source-cache-delta2300.json',D/'paired-endpoint-proof2300.json']);
name='higher2300';rows=[]
with zipfile.ZipFile(D/f'{name}.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(files):
  b=p.read_bytes()
  if p.suffix=='.json':
   try:json.loads(b)
   except Exception:continue
  z.writestr(str(p),b);rows.append({'file':str(p),'bytes':len(b),'sha256':H(b)})
b=(D/f'{name}.zip').read_bytes();parts=[]
for old in D.glob(f'{name}.part*'):old.unlink()
for i in range(0,len(b),285000):
 p=D/f'{name}.part{i//285000:02d}';v=b[i:i+285000];p.write_bytes(v);parts.append({'file':p.name,'sha256':H(v),'bytes':len(v)})
with zipfile.ZipFile(D/f'{name}.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/f'{name}.json').write_text(json.dumps({'scope':'Exact current measured high sample receipts, field recipes and clearly unaccepted diagnostics. Only endpoint proof qualifies a sampled geometry. No production release.','zipSHA':H(b),'bytes':len(b),'files':rows,'parts':parts,'releaseReady':False},indent=2));print(name,len(rows),len(b),len(parts),H(b))
