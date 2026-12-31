"""Same measured ordinary source rig, four broad lower trapezius
raw material candidate geometries against stock. Scientific display
diagnostic only; no whole-motion/clinical or release claim."""
from pathlib import Path
import json,hashlib,sys
D=Path('../grid1400');R=Path('research/20270101-0300');G=Path('../grid0300');O=G/'lower-broad-visual-payload';O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
from gzip import open as gz
r=json.load(gz('research/20261231-0330/stock-broad-receipt0330.json.gz'));assert r['allPassed'];angles=[30,60,90,171];m=dict(scope=__doc__,rig={str(a):next(x['meta']['bones']for x in r['poses']if x['angle']==a)for a in angles},rows=[],releaseReady=False)
for a in angles:
 tag=f'lower-smooth-ambient-a{a}-h16-rank00200';p=D/(tag+'-part');q=json.load(open(p/'receipt.json'));q0=json.load(open(R/(tag+'-part-receipt.json')))
 for k in ['decodedSHA','highSHA','lowSHA','facesSHA','childFaces','childVertices','ownerFloat32Exact','edgeViolations','areaViolations']:assert q[k]==q0[k]
 assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0
 row=dict(mode=f'raw{a}',kind='v59TrapLower',vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[a],releaseReady=False)
 for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  b=(p/f'lower-{fn}.bin').read_bytes();assert H(b)==q[hs];name=('raw-broad-faces.bin'if fn=='faces'else f'raw{a}-{fn}.bin');row[key]=name;row[hs]=q[hs]
  target=O/name
  if target.exists():assert H(target.read_bytes())==q[hs]
  else:target.write_bytes(b)
 m['rows'].append(row)
expected=R/'lower-broad-payload-manifest0300.json'
if expected.exists():assert json.load(open(expected))==m
(O/'manifest.json').write_text(json.dumps(m,indent=2));print([(x['mode'],x['faces'])for x in m['rows']])
