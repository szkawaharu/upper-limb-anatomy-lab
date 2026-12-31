"""Reconstructed B upper and independent shoulder B middle in same
135-degree actual guarded comparison as verified original C anchor.
Only research payload; keep old mesh and unchanged deltoid files."""
from pathlib import Path
import json,hashlib
R=Path('research/20270101-0130');D=Path('../grid1400');P=Path('../grid0130/prior-C-payload');O=Path('../grid0130/shoulder-visual-payload');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
upper='upper-contact-h3-bidirectional-b0130';middle='middle-shoulder-gap-b0130-hybrid';proof=json.load(open(R/'nine-B-exact-comparison0130.json'));assert all(len(x['rows'])==9 and x['candidateInternal']==0 and all(y['added']==0 and y['candidateUnresolved']==0 for y in x['rows'])for x in proof['rows'])
q=json.load(open(R/(middle+'-pairdiff0100.json')));assert q['added']==0 and q['currentInternal']==0 and len(q['currentPerAngle'])==9 and all(x['unresolved']==0 for x in q['currentPerAngle'])
q=json.load(open(R/(middle+'-visual-target-proof0130.json')));assert q['targetClearance']['improved']==269 and q['targetClearance']['worsened']==q['targetClearance']['bonePointNewInside']==q['reciprocalLocal']['worsened']==q['forwardLocal']['worsened']==0
r=json.load(open(R/'middle-shoulder-b-medial-identity0130.json'));assert r['changedMedialVertices']==0
m=json.load(open(P/'manifest.json'));m['scope']=__doc__;m['rows']=[dict(x)for x in m['rows']if x['mode']in ['base','pose-135']];m['releaseReady']=False
for row in m['rows']:
 for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  b=(P/row[key]).read_bytes();assert H(b)==row[hs];(O/row[key]).write_bytes(b)
for k,tag,prefix in [('v59TrapUpper',upper,'trap'),('v59TrapMiddle',middle,'middle')]:
 a=D/(tag+'-part');got=json.load(open(a/'receipt.json'));want=json.load(open(R/(tag+'-part-receipt.json')))
 for k0 in ['sourceFacesSHA','sourceMmSHA','facesSHA','parentSHA','decodedSHA','highSHA','lowSHA','ownerFloat32Exact','edgeViolations','areaViolations']:assert got[k0]==want[k0],(tag,k0)
 assert got['ownerFloat32Exact']and got['edgeViolations']==got['areaViolations']==0
 row=dict(mode='new',kind=k,vertices=got.get('vertices',got.get('childVertices')),faces=got['childFaces'],decodedSHA=got['decodedSHA'],validAngles=[135],releaseReady=False)
 for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  b=(a/f'{prefix}-{fn}.bin').read_bytes();assert H(b)==got[hs];row[key]=f'{tag}-{fn}.bin';row[hs]=got[hs];(O/row[key]).write_bytes(b)
 m['rows'].append(row)
assert len(m['rows'])==6
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('Exact prior and candidate shoulder/depth payload geometry identities verified')
