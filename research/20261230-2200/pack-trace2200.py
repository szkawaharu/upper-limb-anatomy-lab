from pathlib import Path
import hashlib,json,zipfile
D=Path('work2200archive');H=lambda b:hashlib.sha256(b).hexdigest();fs=set()
for d in ['work2200trace1_171875','work2200hold1_171875','work2200holdfix1_171875']:
 for pat in ['*.py','*.sh','*.json','vertex-delta-*.npz','additional-delta-*.npz','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','independent-pose-*/*split.json','bone-cache-*/receipt.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz']:
  for f in Path(d).glob(pat):
   if f.is_file()and not f.is_symlink()and f.stat().st_size<950000:fs.add(f)
for f in [Path('work2200seedtools/audit-single2200.sh'),Path('work2200advance/bone-cache2100.py'),Path('work2130storage/duplicate-manifest2130.json')]:fs.add(f)
rows=[]
with zipfile.ZipFile(D/'trace2200.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for f in sorted(fs):
  b=f.read_bytes()
  if f.suffix=='.json':
   try:json.loads(b)
   except Exception:continue
  z.writestr(str(f),b);rows.append({'file':str(f),'sha256':H(b),'bytes':len(b)})
b=(D/'trace2200.zip').read_bytes();parts=[]
for p in D.glob('trace2200.part*'):p.unlink()
for i in range(0,len(b),285000):
 p=D/f'trace2200.part{i//285000:02d}';v=b[i:i+285000];p.write_bytes(v);parts.append({'file':p.name,'sha256':H(v),'bytes':len(v)})
with zipfile.ZipFile(D/'trace2200.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'trace2200.json').write_text(json.dumps({'scope':'Exact endpoint signed determinant proof and diagnostic recovery, unchanged original thresholds.','files':rows,'parts':parts,'zipSHA':H(b),'bytes':len(b),'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
