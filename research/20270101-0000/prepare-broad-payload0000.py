"""Build a new exact static comparison payload against verified dual
baseline. Reuse unchanged other muscle geometry/rig and exact owner-
preserving field; research-only, no release."""
from pathlib import Path
import json,hashlib,shutil,sys
D=Path('../grid1400');P=Path(sys.argv[2]);O=Path(sys.argv[3]);O.mkdir(parents=True,exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1]
m=json.load(open(P/'manifest.json'));m['scope']=__doc__;base=json.load(open('research/20261231-2330/direct-close-dual2330-parts.json'));rows=[]
for row in m['rows']:
 if row['kind'] in ['v59TrapUpper','v59TrapMiddle'] and row['mode']=='base':a=dict(row)
 elif row['kind'] in ['v60DeltMid','v60DeltPost'] and row['mode']=='candidate':
  a=dict(row);a['mode']='joint' if row['kind']=='v60DeltMid' else 'guard';q=next(x for x in base['rows']if x['id']==row['kind']);assert all(row[k]==q[k]for k in ['decodedSHA','highSHA','lowSHA','facesSHA'])
 else:continue
 for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  p=P/row[k];assert H(p.read_bytes())==row[h];a[k]='dual-base-'+row[k];shutil.copyfile(p,O/a[k])
 rows.append(a)
assert len(rows)==4
Q=D/(tag+'-parts');q=json.load(open(Q/'receipt.json'));assert q['allShapeAndOwnersPassed'];c=json.load(open(Q/'contact-receipt2030.json'));assert not c['internalNew']and not c['unresolved']and c['externalNew']<=1024
for a in q['rows']:
 k=a['id'];row=dict(mode='candidate',kind=k,vertices=a['childVertices'],faces=a['childFaces'],decodedSHA=a['decodedSHA'],releaseReady=False,diagnosticUnaccepted=True)
 for label,h,name in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  f=Q/f'{k}-{name}.bin';row[label]=f'direct-{k}-{name}.bin';row[h]=a[h];assert H(f.read_bytes())==a[h];shutil.copyfile(f,O/row[label])
 rows.append(row)
m['rows']=rows;(O/'manifest.json').write_text(json.dumps(m,indent=2));print('Verified dual base and new exact candidate, six meshes')
