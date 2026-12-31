"""Assemble separately verified exact-source full/compact upper and middle
for same 105 real WebKit research display. No production entry change."""
from pathlib import Path
import json,hashlib,shutil,numpy as np
D=Path('../grid1400');B=D/'actual-fancompact-105-1700';P=D/'actual-dualcompact-105-1730';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(B/'manifest.json'));rows=[]
for row in r['rows']:
 if row['mode'] not in ['upperfit','full','fan']:continue
 for k,sha in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  b=(B/row[k]).read_bytes();assert H(b)==row[sha];(P/row[k]).write_bytes(b)
 rows.append(row)
A=D/'trap-intermediate-105-fancompact1730-part';a=json.load(open(A/'receipt.json'));assert a['ownerFloat32Exact']and a['edgeViolations']==a['areaViolations']==0
row=dict(mode='upperfan',kind='v59TrapUpper',angle=105,validAngles=[105],vertices=a['vertices'],faces=a['childFaces'],decodedSHA=a['decodedSHA'])
for k,sha,ext in [('hi','highSHA','bin'),('lo','lowSHA','bin'),('f','facesSHA','u32')]:
 b=(A/('trap-'+('faces'if k=='f'else k)+'.bin')).read_bytes();assert H(b)==a[sha];fname=f'upperfan-v59TrapUpper-{k}.{ext}';(P/fname).write_bytes(b);row[k]=fname;row[sha]=H(b)
hi=np.fromfile(P/row['hi'],'<f4').astype(float);lo=np.fromfile(P/row['lo'],'<f4').astype(float);assert H((hi+lo).tobytes())==row['decodedSHA']and np.array_equal((hi+lo)-hi,lo)
rows.append(row);(P/'manifest.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,rig=r['rig'],releaseReady=False),indent=2))
print([(a['mode'],a['kind'],a['faces'])for a in rows])
