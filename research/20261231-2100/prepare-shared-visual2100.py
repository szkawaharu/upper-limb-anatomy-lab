"""Research visual payload: same checked posterior source shape in guard
and joint (identical GPU mesh); joint adds exact middle deltoid chart.
The joint candidate is diagnostic only, mixed/bone gates fail."""
from pathlib import Path
import json,hashlib,shutil
D=Path('../grid1400');P=D/'actual-middle-high4-1830';O=D/'actual-shared-h6-2100';O.mkdir(exist_ok=True);R=Path('research/20261231-2100');H=lambda b:hashlib.sha256(b).hexdigest()
tag='shared-preserve-post2100-h6-snapshot200-clusterrepair2100-polish2100'
m=json.load(open('research/20261231-1900/deltpost135-actual-manifest1900.json'));m['scope']=__doc__;m['rows']=[q for q in m['rows']if q['mode']=='base']
for row in m['rows']:
 for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  f=P/row[k];assert H(f.read_bytes())==row[h];shutil.copyfile(f,O/row[k])
Q=D/(tag+'-parts');e=json.load(open(R/'shared-h6-part2100.json'));q=json.load(open(Q/'receipt.json'));assert q['fieldSHA']==e['fieldSHA']and q['allShapeAndOwnersPassed']
for a in q['rows']:
 k=a['id'];b=next(x for x in e['rows']if x['id']==k);assert all(a[t]==b[t]for t in ['decodedSHA','highSHA','lowSHA','facesSHA','sourceWorldOrMmSHA','sourceFacesSHA'])
 mode='guard'if k=='v60DeltPost'else'joint';row=dict(mode=mode,kind=k,vertices=a['childVertices'],faces=a['childFaces'],decodedSHA=a['decodedSHA'],releaseReady=False,diagnosticRejectedByContact=(mode=='joint'))
 for label,h,name in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  f=Q/f'{k}-{name}.bin';row[label]=f'{mode}-{k}-{name}.bin';row[h]=a[h];assert H(f.read_bytes())==a[h];shutil.copyfile(f,O/row[label])
 m['rows'].append(row)
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('12 exact payload buffers, same posterior in guard and joint')
