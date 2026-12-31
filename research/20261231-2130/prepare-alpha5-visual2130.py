"""Research visual comparison: same exact original joint payload versus
contact-attenuated new joint map. Keep trapezius meshes and all stock
body geometry/rig/camera. No public/physical release claim."""
from pathlib import Path
import json,hashlib,shutil
D=Path('../grid1400');P=D/'actual-shared-h6-2100';O=D/'actual-alpha5-2130';O.mkdir(exist_ok=True);R=Path('research/20261231-2130');H=lambda b:hashlib.sha256(b).hexdigest()
tag='mid-contact-alpha-polish2130-5';m=json.load(open(P/'manifest.json'));m['scope']=__doc__
assert len(m['rows'])==4
for row in m['rows']:
 for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  f=P/row[k];assert H(f.read_bytes())==row[h];shutil.copyfile(f,O/row[k])
Q=D/(tag+'-parts');e=json.load(open(R/(tag+'-part2130.json')));q=json.load(open(Q/'receipt.json'));assert q['fieldSHA']==e['fieldSHA']and q['allShapeAndOwnersPassed']
for a in q['rows']:
 k=a['id'];b=next(x for x in e['rows']if x['id']==k);assert all(a[t]==b[t]for t in ['decodedSHA','highSHA','lowSHA','facesSHA','sourceWorldOrMmSHA','sourceFacesSHA'])
 row=dict(mode='candidate',kind=k,vertices=a['childVertices'],faces=a['childFaces'],decodedSHA=a['decodedSHA'],releaseReady=False,diagnosticUnaccepted=True)
 for label,h,name in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  f=Q/f'{k}-{name}.bin';row[label]=f'candidate-{k}-{name}.bin';row[h]=a[h];assert H(f.read_bytes())==a[h];shutil.copyfile(f,O/row[label])
 m['rows'].append(row)
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('18 exact payload buffers, 6 independently replayable meshes')
