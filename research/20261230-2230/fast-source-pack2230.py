"""Optional short-lived, byte-verified recovery of immutable research
source. Existing GitHub exact recipe archives remain the durable source.
No release, no user data or external source credentials."""
from pathlib import Path
import json,hashlib,zipfile,os
H=lambda b:hashlib.sha256(b).hexdigest();D=Path('work2230fast')
A=Path('work1730adaptexact/expanded-source');q=json.load(open(A/'compact-common-partition1200.json'));assert q['facesSHA']=='ad60f0ae6fb1a08c4666ff04aef48d6e87949b9b62c01cfc728657d76c495faa' and q['usedSHA']=='0199bc3f732c2423c2f02bb54fe1cb168f9e5a0557d6fa82764509e6fedbdc3c' and q['sourceExactSHA']=='0a45d527c60ba635eb599ef118095de02a7c378eea1cace0d07e004f4041df48'
i=json.load(open('work2000advance/independent-chart2000.json'));e=json.load(open('work0700/repo/research/20261230-2000/independent-chart2000.json'));assert all(i[k]==e[k]for k in ['vertices','facesSHA','usedSHA','sourceSHA','sourceExactSHA','gridDefinition','baseSHA','fineSHA','outsideSHA'])
files=[]
for f in A.iterdir():
 if f.is_file():files.append((str(f),f))
for f in Path('/tmp/native-lat-field0200').iterdir():
 if f.is_file():files.append(('native-lat-field0200/'+f.name,f))
for f in Path('work2000advance').glob('independent-*'):
 if f.is_file():files.append((str(f),f))
for f in Path('work1230/results').glob('constrained-neighbor-*-8-0.2-300-0.49-0.171200.npz'):files.append((str(f),f))
for f in Path('work1300/results').glob('low-grid-owner-*1300.npz'):files.append((str(f),f))
rows=[]
with zipfile.ZipFile(D/'source-cache2230.zip','w',zipfile.ZIP_DEFLATED,compresslevel=4)as z:
 for name,f in sorted(files):
  b=f.read_bytes();z.writestr(name,b);rows.append({'file':name,'bytes':len(b),'sha256':H(b)})
with zipfile.ZipFile(D/'source-cache2230.zip') as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
b=(D/'source-cache2230.zip').read_bytes();parts=[]
for j in range(0,len(b),20_000_000):
 p=D/f'source-cache2230.part{j//20_000_000:02d}';v=b[j:j+20_000_000];p.write_bytes(v);parts.append({'file':p.name,'sha256':H(v),'bytes':len(v)})
assert len(parts)<=6
(D/'source-cache2230.json').write_text(json.dumps({'scope':__doc__,'zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'releaseReady':False},indent=2));print(len(b),len(parts),H(b))
