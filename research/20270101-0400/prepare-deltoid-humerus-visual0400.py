"""Same measured 135° human body raw three trapezius charts and separately
two separately evaluated exact closed humerus gap or clearance deltoid candidates. Only the deltoid field changes.
Ordinary render diagnostic; no anatomical/clinical/release claim."""
from pathlib import Path
import hashlib,json
R=Path('research/20270101-0400');R0=Path('research/20270101-0200');R1=Path('research/20270101-0300');D=Path('../grid1400');P=Path('../grid0300/trap-three-high-visual-payload');O=Path('../grid0400/deltoid-humerus-visual-payload');O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
old=json.load(open(P/'manifest.json'));assert old==json.load(open(R1/'trap-three-high-visual-manifest0300.json'));m=dict(scope=__doc__,rig=old['rig'],rows=[],releaseReady=False)
for row in old['rows']:
 if row['mode'] not in ['pose-135','raw135']:continue
 for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]+([('normal','normalSHA')]if 'normal'in row else []):
  b=(P/row[key]).read_bytes();assert H(b)==row[hs];(O/row[key]).write_bytes(b)
 m['rows'].append(row)
for mode,tag in [('delt-gap135','deltoid-humerus-gap-c0400'),('delt-clear135','deltoid-humerus-clearance-a0400')]:
 P=D/(tag+'-parts');r=json.load(open(P/'receipt.json'));q0=json.load(open(R/(tag+'-parts-receipt.json')));assert r['allShapeAndOwnersPassed'] and q0['allShapeAndOwnersPassed']
 for q in r['rows']:
  k=q['id'];old=next(x for x in q0['rows']if x['id']==k)
  for key in ['decodedSHA','facesSHA','highSHA','lowSHA','childFaces','ownerFloat32Exact','edgeViolations','areaViolations']:assert q[key]==old[key],(k,key)
  row=dict(mode=mode,kind=k,vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[135],releaseReady=False)
  for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   b=(P/f'{k}-{fn}.bin').read_bytes();assert H(b)==q[hs];file=f'{mode}-{k}-{fn}.bin';row[key]=file;row[hs]=q[hs];(O/file).write_bytes(b)
  m['rows'].append(row)
assert len(m['rows'])==9
expected=R/'deltoid-humerus-visual-manifest0400.json'
if expected.exists():assert json.load(open(expected))==m
(O/'manifest.json').write_text(json.dumps(m,indent=2));print([(x['mode'],x['kind'],x['faces'])for x in m['rows']])
