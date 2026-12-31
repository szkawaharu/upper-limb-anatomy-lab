"""Assemble exact 135 + measured134.5 research-only static endpoint
payload. Trapezius meshes remain unchanged because their measured bones
are byte-identical at these two poses. Other muscles draw stock."""
from pathlib import Path
import json,sys,hashlib,shutil,gzip
R=Path('research/20270101-0000');P=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(parents=True,exist_ok=True);tag='direct-neighbor-postant-guard0000';D=Path('../grid1400')/(tag+'-parts');H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));m['scope']=__doc__;nr=json.load(open(R/'neighbor-rig0000.json'));assert set(m['rig'])=={'135'} and nr['pose']['elev']==134.5
actual=json.load(gzip.open(R/'broad-webkit-receipt0000.json.gz'))['frames'][1]['bones']
for k in ['scapula','clavicle']:
 assert nr['boneRig'][k]==actual[k]
 assert all(abs(a-b)<=1e-12 for key in actual[k]for a,b in zip(actual[k][key],m['rig']['135'][k][key]))
m['rig']['134.5']=nr['boneRig'];old=json.load(open(R/'direct-broad-normal0000-parts.json'));rows=[]
for q in m['rows']:
 if q['mode'] not in ['base','candidate']:continue
 if q['mode']=='candidate':
  x=next(r for r in old['rows']if r['id']==q['kind']);assert all(q[k]==x[k]for k in ['highSHA','lowSHA','facesSHA','decodedSHA'])
 for key,sha in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  p=P/q[key];assert H(p.read_bytes())==q[sha];shutil.copyfile(p,O/q[key])
 rows.append(q)
assert len(rows)==4
nr=json.load(open(D/'receipt.json'));assert nr['angle']==134.5 and nr['allShapeAndOwnersPassed'];c=json.load(open(D/'contact-receipt2030.json'));assert c['externalNew']==1022 and c['internalNew']==0 and c['unresolved']==0
for a in nr['rows']:
 k=a['id'];row=dict(mode='neighbor',kind=k,vertices=a['childVertices'],faces=a['childFaces'],decodedSHA=a['decodedSHA'],releaseReady=False,diagnosticUnaccepted=True)
 for label,h,name in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  f=D/f'{k}-{name}.bin';row[label]=f'neighbor-{k}-{name}.bin';row[h]=a[h];assert H(f.read_bytes())==a[h];shutil.copyfile(f,O/row[label])
 rows.append(row)
m['rows']=rows;(O/'manifest.json').write_text(json.dumps(m,indent=2));print('exact two-pose six mesh payload; discrete research only')
