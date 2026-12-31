"""Measured broad-angle same-model exact raw and residual LOD payload.
No source/attachment/clinical/release claim, and no physical-device approval."""
from pathlib import Path
import json,hashlib
from gzip import open as gz
D=Path('../grid1400');R=Path('research/20270101-0330');R1=Path('research/20270101-0300');R0=Path('research/20270101-0200');G=Path('../grid0330');O=G/'lower-residual-visual-payload';O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(gz(R1/'stock-broad-receipt0300.json.gz'));assert r['allPassed'];angles=[30,60,90,171];m=dict(scope=__doc__,rig={str(a):next(x['meta']['bones']for x in r['poses']if x['angle']==a)for a in angles},rows=[],releaseReady=False)
for a in angles:
 seed=f'lower-scapula-gap-a{a}-0300' if a in [30,60] else 'lower-smooth-ambient-a90-h16-rank00200' if a==90 else 'lower-scapula-gap-a0200'
 for mode,tag,Q in [('raw',seed,R0 if a==171 else R1),('lod',f'lower-lod-residual-a{a}-0330',R)]:
  p=D/(tag+'-part');q=json.load(open(p/'receipt.json'));q0=json.load(open(Q/(tag+'-part-receipt.json')))
  for k in ['decodedSHA','highSHA','lowSHA','facesSHA','childFaces','childVertices','ownerFloat32Exact','edgeViolations','areaViolations']:assert q[k]==q0[k],(tag,k)
  assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0
  row=dict(mode=f'{mode}{a}',kind='v59TrapLower',vertices=q['childVertices'],faces=q['childFaces'],decodedSHA=q['decodedSHA'],validAngles=[a],releaseReady=False)
  for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   b=(p/f'lower-{fn}.bin').read_bytes();assert H(b)==q[hs];name=(f'{mode}-broad-faces.bin'if fn=='faces'else f'{mode}{a}-{fn}.bin');row[key]=name;row[hs]=q[hs]
   target=O/name
   if target.exists():assert H(target.read_bytes())==q[hs]
   else:target.write_bytes(b)
  m['rows'].append(row)
expected=R/'lower-residual-payload-manifest0330.json'
if expected.exists():assert json.load(open(expected))==m
(O/'manifest.json').write_text(json.dumps(m,indent=2));print([(x['mode'],x['faces'])for x in m['rows']])
