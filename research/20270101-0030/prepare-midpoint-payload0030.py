"""Exact three discrete measured-pose payload. All other muscles unchanged;
no dynamic interpolation, deployment, or release acceptance."""
from pathlib import Path
import json,sys,hashlib,shutil,gzip
R=Path('research/20270101-0030');Old=Path('research/20270101-0000');P=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(parents=True,exist_ok=True);tag=sys.argv[3];D=Path('../grid1400')/(tag+'-parts');H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));m['scope']=__doc__;assert set(m['rig'])=={'135','134.5'}
r=json.load(open(Old/'neighbor-rig134p75-0000.json'));assert r['pose']['elev']==134.75
prior=json.load(gzip.open(Old/'neighbor-webkit-receipt0000.json.gz'));f=prior['frames'][6];assert f['bones']==r['boneRig']and f['capture']['sha']==r['captureSHA']
for q in [prior['frames'][4],prior['frames'][5]]:
 for k in ['scapula','clavicle']:assert q['bones'][k]==r['boneRig'][k]
m['rig']['134.75']=r['boneRig'];rows=[]
for q in m['rows']:
 if q['mode'] not in ['base','candidate','neighbor']:raise AssertionError(q)
 if q['mode']!='base':
  t={'candidate':'direct-broad-normal0000','neighbor':'direct-neighbor-postant-guard0000'}[q['mode']];d=json.load(open(Old/(t+'-parts.json')));x=next(a for a in d['rows']if a['id']==q['kind']);assert all(q[k]==x[k]for k in ['highSHA','lowSHA','facesSHA','decodedSHA'])
 for key,sha in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  p=P/q[key];assert H(p.read_bytes())==q[sha];shutil.copyfile(p,O/q[key])
 rows.append(q)
assert len(rows)==6
nr=json.load(open(D/'receipt.json'));assert nr['angle']==134.75 and nr['allShapeAndOwnersPassed'];c=json.load(open(D/'contact-receipt2030.json'));assert c['externalNew']<=1019 and c['internalNew']==0 and c['unresolved']==0
for a in nr['rows']:
 k=a['id'];q=dict(mode='middle',kind=k,vertices=a['childVertices'],faces=a['childFaces'],decodedSHA=a['decodedSHA'],releaseReady=False,diagnosticUnaccepted=True)
 for label,h,name in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  p=D/f'{k}-{name}.bin';q[label]=f'middle-{k}-{name}.bin';q[h]=a[h];assert H(p.read_bytes())==a[h];shutil.copyfile(p,O/q[label])
 rows.append(q)
m['rows']=rows;(O/'manifest.json').write_text(json.dumps(m,indent=2));print('8 exact mesh payloads, three measured discrete rigs, no interpolation')
