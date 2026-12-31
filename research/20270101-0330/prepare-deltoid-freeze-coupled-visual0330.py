"""Same measured 135° human body raw three trapezius charts and separately
two exact closed deltoid freeze candidates. Only the deltoid field changes.
Ordinary render diagnostic; no anatomical/clinical/release claim."""
from pathlib import Path
import hashlib,json
R=Path('research/20270101-0330');R0=Path('research/20270101-0200');R1=Path('research/20270101-0300');D=Path('../grid1400');P=Path('../grid0300/trap-three-high-visual-payload');O=Path('../grid0330/deltoid-freeze-coupled-visual-payload');O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
old=json.load(open(P/'manifest.json'));assert old==json.load(open(R1/'trap-three-high-visual-manifest0300.json'));m=dict(scope=__doc__,rig=old['rig'],rows=[],releaseReady=False)
for row in old['rows']:
 if row['mode'] not in ['pose-135','raw135']:continue
 for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]+([('normal','normalSHA')]if 'normal'in row else []):
  b=(P/row[key]).read_bytes();assert H(b)==row[hs];(O/row[key]).write_bytes(b)
 m['rows'].append(row)
tag='deltoid-scapula-gap-freeze0200';P=D/(tag+'-parts');r=json.load(open(P/'receipt.json'));q0=json.load(open(R0/(tag+'-parts-receipt.json')));assert r['allShapeAndOwnersPassed'] and q0['allShapeAndOwnersPassed']
for q in r['rows']:
 k=q['id'];old=next(x for x in q0['rows']if x['id']==k)
 for key in ['decodedSHA','facesSHA','highSHA','lowSHA','childFaces','ownerFloat32Exact','edgeViolations','areaViolations']:assert q[key]==old[key],(k,key)
 row=dict(mode='delt-freeze135',kind=k,vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[135],releaseReady=False)
 for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  b=(P/f'{k}-{fn}.bin').read_bytes();assert H(b)==q[hs];file=f'freeze-{k}-{fn}.bin';row[key]=file;row[hs]=q[hs];(O/file).write_bytes(b)
 m['rows'].append(row)
assert len(m['rows'])==7
expected=R/'deltoid-freeze-coupled-visual-manifest0330.json'
if expected.exists():assert json.load(open(expected))==m
(O/'manifest.json').write_text(json.dumps(m,indent=2));print([(x['mode'],x['kind'],x['faces'])for x in m['rows']])
