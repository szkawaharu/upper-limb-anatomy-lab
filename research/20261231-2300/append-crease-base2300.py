"""Add the original independent residual candidate as a comparison-only
mode against combined crease correction. Checks exact local proof identity."""
from pathlib import Path
import json,hashlib,shutil
R=Path('research/20261231-2300');D=Path('../grid1400');O=Path('../grid2230/direct-actual-payload');H=lambda b:hashlib.sha256(b).hexdigest();tag='direct-residual-post2300';P=D/(tag+'-parts')
a=json.load(open(P/'receipt.json'));b=json.load(open(R/(tag+'-parts.json')));assert a['fieldSHA']==b['fieldSHA']and a['allShapeAndOwnersPassed']
for x,y in zip(a['rows'],b['rows']):assert all(x[k]==y[k]for k in ['id','sourceWorldOrMmSHA','sourceFacesSHA','childVertices','childFaces','ownerFloat32Exact','virtualOwnerFloat32Exact','edgeViolations','areaViolations','decodedSHA','highSHA','lowSHA','facesSHA','parentSHA','sourceMmSHA'])
c=json.load(open(R/(tag+'-pairdiff.json')));assert c['added']==c['removed']==c['currentInternal']==c['currentUnresolved']==0 and c['currentExternal']==1025
m=json.load(open(O/'manifest.json'));assert len(m['rows'])==6
for x in a['rows']:
 k=x['id'];row=dict(mode='creaseBase',kind=k,vertices=x['childVertices'],faces=x['childFaces'],decodedSHA=x['decodedSHA'],releaseReady=False,diagnosticUnaccepted=True)
 for label,h,name in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  f=P/f'{k}-{name}.bin';row[label]=f'crease-base-{k}-{name}.bin';row[h]=x[h];assert H(f.read_bytes())==x[h];shutil.copyfile(f,O/row[label])
 m['rows'].append(row)
assert len(m['rows'])==8;(O/'manifest.json').write_text(json.dumps(m,indent=2))
