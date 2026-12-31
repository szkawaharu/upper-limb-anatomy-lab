"""Same exact native high-135 body (three traps and two deltoids), replace
only middle-trapezius candidate after independent geometry and contact
screen. Actual visual diagnostic, no coverage mandate or release."""
from pathlib import Path
import json,hashlib,sys,os
D=Path('../grid1400');G=Path('../grid0600');P=Path(sys.argv[1]);tag=sys.argv[2];O=Path(os.environ.get('QA_OUT_PAYLOAD',str(G/'middle-visible-payload0600')));O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
old=json.load(open(P/'manifest.json'));assert old==json.load(open('research/20270101-0530/deltoid-h3-visual-manifest0530.json'))
m=dict(scope=__doc__,rig=old['rig'],rows=[],releaseReady=False)
for q in old['rows']:
 if q['mode']in ['raw135','pose-135']:
  for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
   b=(P/q[key]).read_bytes();assert H(b)==q[hs];(O/q[key]).write_bytes(b)
  m['rows'].append(q)
p=D/(tag+'-part');r=json.load(open(p/'receipt.json'));q=json.load(open(Path('research/20270101-0630')/(tag+'-part-receipt.json')))
assert all(r[k]==q[k]for k in ['decodedSHA','facesSHA','highSHA','lowSHA','childFaces','ownerFloat32Exact','virtualOwnerFloat32Exact','edgeViolations','areaViolations'])
assert r['ownerFloat32Exact']and r['virtualOwnerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
row=dict(mode='middle-clear135',kind='v59TrapMiddle',vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[135],releaseReady=False)
for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
 b=(p/f'middle-{fn}.bin').read_bytes();assert H(b)==q[hs];name=f'middle-clear135-{fn}.bin';row[key]=name;row[hs]=q[hs];(O/name).write_bytes(b)
m['rows'].append(row);assert len(m['rows'])==6
expected=Path(os.environ.get('QA_EXPECTED','research/20270101-0630/middle-crease-d3-payload-manifest0630.json'))
if expected.exists():assert json.load(open(expected))==m
(O/'manifest.json').write_text(json.dumps(m,indent=2))
