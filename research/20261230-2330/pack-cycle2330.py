from pathlib import Path
import json,hashlib,zipfile
D=Path('work2330archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set()
for dn in ['work2330next','work2330raw','work2330normal','work2330second','work2330grad','work2330adaptive','work2330transfer','work2330advance','work2330mid','work2330future','work2330interp','work2330self','work2330cache','work2330rig','work2330rendernext']:
 for pat in ['*.py','*.sh','*.mjs','*.pending','*.cjs','*.json','vertex-delta-*.npz','additional-delta-*.npz','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','independent-pose-*/*split.json','bone-cache-*/receipt.json','hold*-pose-*/*split.json','minslack-pose-*/*split.json','bridge-pose-*/*split.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','strict/*.json','strict/vertex-delta-*.npz','actual-correspondence-*.json.gz','*.log','linear-*/receipt.json','linear-*/dimension.json','owner-robust-*/receipt.json']:
  for p in Path(dn).glob(pat):
   if p.is_file()and p.stat().st_size<1200000 and not p.name.startswith('all-shared-pairs') and 'possible' not in p.name and not (p.name.startswith('source-label-union') and p.suffix=='.npz'):files.add(p)
# Externally verified images and prior source already committed individually; no duplicated full coordinates/fields.
for p in [D/'xor-field2330.py',D/'xor-fields2330.zip',D/'source-cache-delta2330.py',D/'source-cache-delta2330.npz',D/'source-cache-delta2330.json']:
 assert p.is_file(),p;files.add(p)
name='cycle2330';rows=[];seen={};aliases=[]
with zipfile.ZipFile(D/f'{name}.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(files):
  b=p.read_bytes()
  if p.suffix=='.json':
   try:json.loads(b)
   except Exception:continue
  h=H(b)
  if h in seen:aliases.append({'source':seen[h],'target':str(p),'bytes':len(b),'sha256':h});continue
  seen[h]=str(p);z.writestr(str(p),b);rows.append({'file':str(p),'bytes':len(b),'sha256':h})
 q=D/'aliases2330.json';q.write_text(json.dumps({'scope':'Omitted byte-identical duplicates; exact restore aliases with no deletion','aliases':aliases},indent=2));
 for p in [q,D/'restore-aliases2330.py']:
  b=p.read_bytes();z.writestr(str(p),b);rows.append({'file':str(p),'bytes':len(b),'sha256':H(b)})
b=(D/f'{name}.zip').read_bytes();parts=[]
for old in D.glob(f'{name}.part*'):old.unlink()
for i in range(0,len(b),285000):
 p=D/f'{name}.part{i//285000:02d}';v=b[i:i+285000];p.write_bytes(v);parts.append({'file':p.name,'sha256':H(v),'bytes':len(v)})
with zipfile.ZipFile(D/f'{name}.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/f'{name}.json').write_text(json.dumps({'scope':'Actual midpoint paired and fixed 1.25 sampled numerical proof, exact XOR field recovery and clearly unaccepted candidate diagnostics. Only complete proof qualifies a pose; no release.','zipSHA':H(b),'bytes':len(b),'files':rows,'parts':parts,'releaseReady':False},indent=2));print(name,len(rows),len(b),len(parts),H(b))
