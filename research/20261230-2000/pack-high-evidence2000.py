from pathlib import Path
import hashlib,json,zipfile
D=Path('work2000archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set()
def add(pat):
 for p in Path('.').glob(pat):
  if p.is_file()and not p.is_symlink() and p.stat().st_size<700000:files.add(p)
for d in ['work2000b921','work2000h968','work2000h100','work2000h106disj','work2000bonefix106','work2000h112disj','work2000bonefix']:
 for p in ['*.py','*.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','vertex-delta-*.npz','independent-pose-*/*split.json','prism-pose-*/*split.json','prism-pose-*/*bone1200.json','prism-pose-*/*bone-fast2000.json','prism-pose-*/compact-common-metrics1200.json']:add(d+'/'+p)
for p in ['actual-sampled-deviation2000.*','bone-owner-rigid*.json','bone-owner-rigid2000.py']:add('work2000interp/'+p)
for p in ['actual-correspondence2000.py','actual-harmonic2000.py','predict-actual2000.py','eval-advance2000.py','vertex-disjunctive-solve-*.json','independent-chart2000.py','independent-eval2000.py','independent-chart2000.json','independent-equivalence2000.json','bone-fast2000.py','bone-fast-equivalence2000.json','bone-fast-slide-equivalence2000.json','material-component2000.py','vertex-disjunctive2000.py','solve-axis-wide2000.py','prep-axis1930.py','solve-axis1930.py','patch-prism-high1930.py']:add('work2000advance/'+p)
rows=[]
with zipfile.ZipFile(D/'high-evidence2000.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for f in sorted(files):
  raw=f.read_bytes();z.writestr(str(f),raw);rows.append({'file':str(f),'sha256':H(raw),'bytes':len(raw)})
b=(D/'high-evidence2000.zip').read_bytes();parts=[]
for i in range(0,len(b),285000):
 p=D/f'high-evidence2000.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'high-evidence2000.zip')as z:assert z.testzip() is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'high-evidence2000.json').write_text(json.dumps({'scope':'Higher endpoints and incomplete/rejected candidate evidence; partial receipt is not acceptance; no clinical/device claim.','zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
