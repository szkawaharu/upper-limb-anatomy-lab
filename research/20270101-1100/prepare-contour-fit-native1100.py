"""Fresh broad numerical shape diagnostic on ordinary same-body measured
135 render. Hold previous upper and middle trapezius candidates fixed.
Compare unchanged stock deltoid to fresh common chart; not adopted."""
from pathlib import Path
import numpy as np,hashlib,json
G=Path('../grid1100');D=Path('../grid1400');P=G/'native-payload';O=G/'fresh-native-payload';O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();tag='shared-contour-sourcefit1100'
old=json.load(open(P/'manifest.json'));m=dict(scope=__doc__,rig=old['rig'],rows=[],releaseReady=False)
for q in old['rows']:
 if (q['kind'],q['mode']) not in [('v59TrapUpper','lip100135'),('v59TrapMiddle','raw135')]:continue
 for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  b=(P/q[key]).read_bytes();assert H(b)==q[hs];(O/q[key]).write_bytes(b)
 m['rows'].append(q)
p=D/(tag+'-parts');r=json.load(open(p/'receipt.json'));assert r['allShapeAndOwnersPassed']
for q in r['rows']:
 k=q['id'];row=dict(mode='delt-clear135',kind=k,vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[135],releaseReady=False)
 for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  b=(p/f'{k}-{fn}.bin').read_bytes();assert H(b)==q[hs];name=f'delt-clear135-{k}-{fn}.bin';row[key]=name;row[hs]=q[hs];(O/name).write_bytes(b)
 m['rows'].append(row)
(O/'manifest.json').write_text(json.dumps(m,indent=2))
