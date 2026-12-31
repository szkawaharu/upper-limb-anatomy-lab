"""Verified 135-degree same-body research visual payload. Keep exact
upper/middle/other deltoid meshes and rig from last actual comparison.
Compare raw lower material and source-conforming LOD B only."""
from pathlib import Path
import json,hashlib,sys
R=Path('research/20270101-0230');D=Path('../grid1400');P=Path(sys.argv[1]if len(sys.argv)>1 else '../grid0130/shoulder-visual-payload');O=Path(sys.argv[2]if len(sys.argv)>2 else '../grid0230/lower-high-visual-payload');O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
old=json.load(open(P/'manifest.json'));m=dict(scope=__doc__,rig=old['rig'],rows=[],releaseReady=False)
for row in old['rows']:
 if row['mode'] not in ['new','pose-135']:continue
 for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  b=(P/row[key]).read_bytes();assert H(b)==row[hs];(O/row[key]).write_bytes(b)
 if 'normal' in row:
  b=(P/row['normal']).read_bytes();assert H(b)==row['normalSHA'];(O/row['normal']).write_bytes(b)
 m['rows'].append(row)
for mode,tag in [('raw135','lower-scapula-gap-a0200'),('lod135','lower-lod-chart-b135-0230')]:
 a=D/(tag+'-part');q=json.load(open(a/'receipt.json'));expected=json.load(open((Path('research/20270101-0200')if mode=='raw135'else R)/(tag+'-part-receipt.json')))
 for key in ['decodedSHA','facesSHA','highSHA','lowSHA','childFaces','childVertices','sourceMmSHA','parentSHA','ownerFloat32Exact','edgeViolations','areaViolations']:assert q[key]==expected[key],(tag,key)
 row=dict(mode=mode,kind='v59TrapLower',vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[135],releaseReady=False)
 for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  b=(a/f'lower-{fn}.bin').read_bytes();assert H(b)==q[hs];name=f'{mode}-{fn}.bin';row[key]=name;row[hs]=q[hs];(O/name).write_bytes(b)
 m['rows'].append(row)
assert len(m['rows'])==6
expected=R/'lower-high-payload-manifest0230.json'
if expected.exists():assert m==json.load(open(expected)), 'payload manifest differs from locally audited source'
(O/'manifest.json').write_text(json.dumps(m,indent=2));print([(x['mode'],x['kind'],x['faces'])for x in m['rows']])
