"""Exact native same-body diagnostic payload; baseline is unchanged H6 raw
source comparator, not an adopted shape. Optional local trial only after
independent exact and sampled screens. No display switch in production."""
from pathlib import Path
import numpy as np,hashlib,json,sys
G=Path('../grid1100');P=Path('../grid1030/middle-ci/payload');O=G/'native-payload';O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();base='posterior-proximal-h3-base1030';tag=sys.argv[1]if len(sys.argv)>1 else None
old=json.load(open(P/'manifest.json'));m=dict(scope=__doc__,rig=old['rig'],rows=[],releaseReady=False)
for q in old['rows']:
 if (q['kind'],q['mode']) not in [('v59TrapUpper','lip100135'),('v59TrapMiddle','raw135')]:continue
 for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  b=(P/q[key]).read_bytes();assert H(b)==q[hs];(O/q[key]).write_bytes(b)
 m['rows'].append(q)
for mode,t in [('pose-135',base)]+([('delt-clear135',tag)]if tag else[]):
 p=G/(t+'-parts');r=json.load(open(p/'receipt.json'));assert r['allShapeAndOwnersPassed']
 for q in r['rows']:
  k=q['id'];row=dict(mode=mode,kind=k,vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[135],releaseReady=False)
  for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   b=(p/f'{k}-{fn}.bin').read_bytes();assert H(b)==q[hs];name=f'{mode}-{k}-{fn}.bin';row[key]=name;row[hs]=q[hs];(O/name).write_bytes(b)
  m['rows'].append(row)
(O/'manifest.json').write_text(json.dumps(m,indent=2))
