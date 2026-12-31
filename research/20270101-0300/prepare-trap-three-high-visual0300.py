"""All three source-conforming trapezius display LODs and authoritative
raw charts at identical measured135° rig. Same deltoids and other
muscles. Research visual only; no whole-range/clinical/release claim."""
from pathlib import Path
import json,hashlib
D=Path('../grid1400');R=Path('research/20270101-0300');G=Path('../grid0300');P=Path('../grid0130/shoulder-visual-payload');O=G/'trap-three-high-visual-payload';O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
old=json.load(open(P/'manifest.json'));m=dict(scope=__doc__,rig=old['rig'],rows=[],releaseReady=False)
for row in old['rows']:
 if row['mode']!='pose-135':continue
 for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  b=(P/row[key]).read_bytes();assert H(b)==row[hs];(O/row[key]).write_bytes(b)
 if 'normal' in row:
  b=(P/row['normal']).read_bytes();assert H(b)==row['normalSHA'];(O/row['normal']).write_bytes(b)
 m['rows'].append(row)
spec=[('upper','v59TrapUpper','trap','upper-contact-h3-bidirectional-b0130','upper-lod-depth2-chart135-0300',Path('research/20270101-0130')),('middle','v59TrapMiddle','middle','middle-shoulder-gap-b0130-hybrid','middle-lod-depth2-chart135-0300',Path('research/20270101-0130')),('lower','v59TrapLower','lower','lower-scapula-gap-a0200','lower-lod-depth2-chart135-0300',Path('research/20270101-0200'))]
for name,k,pfx,raw,lod,R0 in spec:
 for mode,tag,exp in [('raw135',raw,R0),('lod135',lod,R)]:
  P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));want=json.load(open(exp/(tag+'-part-receipt.json')))
  for key in ['decodedSHA','facesSHA','highSHA','lowSHA','childFaces','ownerFloat32Exact','edgeViolations','areaViolations']:assert q[key]==want[key],(name,mode,key)
  row=dict(mode=mode,kind=k,vertices=q.get('childVertices',q.get('vertices')),faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[135],releaseReady=False)
  for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   b=(P/f'{pfx}-{fn}.bin').read_bytes();assert H(b)==q[hs];file=f'{mode}-{name}-{fn}.bin';row[key]=file;row[hs]=q[hs];(O/file).write_bytes(b)
  m['rows'].append(row)
assert len(m['rows'])==8
expected=R/'trap-three-high-visual-manifest0300.json'
if expected.exists():assert json.load(open(expected))==m
(O/'manifest.json').write_text(json.dumps(m,indent=2));print([(x['mode'],x['kind'],x['faces'])for x in m['rows']])
