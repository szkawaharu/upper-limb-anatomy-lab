"""Same fixed actual three raw trapezii, same posterior deltoid, same
135° measured body. Compare H3 base and guarded clearance only."""
from pathlib import Path
import hashlib,json
D=Path('../grid1400');G=Path('../grid0400');P=Path('../grid0300/trap-three-high-visual-payload');O=G/'deltoid-h3-visual0530';O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();base='deltoid-humerus-localh3-base-b0400';tag='deltoid-h3-clearance0530-guard1'
old=json.load(open(P/'manifest.json'));assert old==json.load(open('research/20270101-0300/trap-three-high-visual-manifest0300.json'))
m=dict(scope=__doc__,rig=old['rig'],rows=[],releaseReady=False)
for q in old['rows']:
 if q['mode']=='raw135' and q['kind']in ['v59TrapUpper','v59TrapMiddle']:
  for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
   b=(P/q[key]).read_bytes();assert H(b)==q[hs];(O/q[key]).write_bytes(b)
  m['rows'].append(q)
p=D/'lower-visible-seam-a135-interguard2-0330-part';q=json.load(open(p/'receipt.json'))
row=dict(mode='raw135',kind='v59TrapLower',vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[135],releaseReady=False)
for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
 b=(p/f'lower-{fn}.bin').read_bytes();assert H(b)==q[hs];name=f'raw135-lower-{fn}.bin';row[key]=name;row[hs]=q[hs];(O/name).write_bytes(b)
m['rows'].append(row)
for mode,t in [('pose-135',base),('delt-clear135',tag)]:
 p=D/(t+'-parts');r=json.load(open(p/'receipt.json'));assert r['allShapeAndOwnersPassed']
 for q in r['rows']:
  k=q['id'];row=dict(mode=mode,kind=k,vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[135],releaseReady=False)
  for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   b=(p/f'{k}-{fn}.bin').read_bytes();assert H(b)==q[hs];name=f'{mode}-{k}-{fn}.bin';row[key]=name;row[hs]=q[hs];(O/name).write_bytes(b)
  m['rows'].append(row)
assert len(m['rows'])==7
expected=Path('research/20270101-0530/deltoid-h3-visual-manifest0530.json')
if expected.exists():assert json.load(open(expected))==m
(O/'manifest.json').write_text(json.dumps(m,indent=2))
