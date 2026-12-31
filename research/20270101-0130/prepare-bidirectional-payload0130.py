"""Fresh decode of screened upper H3 and middle H2 candidate on prior
same-body three-anchor measured rig. Keep all six deltoid meshes byte
identical. No extension beyond tested anchors, no public release."""
from pathlib import Path
import json,hashlib,shutil,sys
R=Path('research/20270101-0130');R0=Path('research/20270101-0100');D=Path('../grid1400');P=Path('../grid0030/midpoint-payload-ci');O=Path('../grid0130/bidirectional-payload');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
upper='upper-contact-h3-bidirectional-a0130';middle='middle-trap-localh2-depth-edges0100'
proof=json.load(open(R/(upper+'-pairdiff0100.json')));assert proof['added']==0 and proof['removed']>0 and proof['currentInternal']==0 and all(a['unresolved']==0 for a in proof['currentPerAngle'])
f=json.load(open(R/(upper+'-middle-depth-witness0100.json')));r=json.load(open(R/(upper+'-reciprocal-pads0130.json')));assert f['worsened']==0 and f['uncertain']==0 and all(x['worsened']==0 and x['uncertain']==0 for x in r['rows'])
m=json.load(open(P/'manifest.json'));m['scope']=__doc__;m['rows']=[dict(x)for x in m['rows']];m['releaseReady']=False
specs={'v59TrapUpper':(upper,'trap',R),'v59TrapMiddle':(middle,'middle',R0)}
for row in m['rows']:
 if row['kind']in specs:
  tag,prefix,root=specs[row['kind']];a=D/(tag+'-part');got=json.load(open(a/'receipt.json'));want=json.load(open(root/(tag+'-part-receipt.json')))
  for k in ['sourceFacesSHA','sourceMmSHA','facesSHA','parentSHA','decodedSHA','highSHA','lowSHA','ownerFloat32Exact','edgeViolations','areaViolations']:assert got[k]==want[k],(tag,k)
  assert got['ownerFloat32Exact'] and got['edgeViolations']==got['areaViolations']==0
  row.update(vertices=got.get('vertices',got.get('childVertices')),faces=got['childFaces'],decodedSHA=got['decodedSHA'],validAngles=[134.5,134.75,135],scope='exact sampled anchors only',releaseReady=False)
  for key,hs,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   b=(a/f'{prefix}-{fn}.bin').read_bytes();assert H(b)==got[hs];row[key]=f'{tag}-{fn}.bin';row[hs]=got[hs];(O/row[key]).write_bytes(b)
  row.pop('normal',None);row.pop('normalSHA',None)
 else:
  for key,hs in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
   b=(P/row[key]).read_bytes();assert H(b)==row[hs];(O/row[key]).write_bytes(b)
assert len(m['rows'])==8
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('Exact upper/middle and deltoid payload identities verified',flush=True)
