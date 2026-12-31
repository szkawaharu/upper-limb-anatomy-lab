"""Restore prior verified combined closeup split payload, use its exact meshes as
joint baseline, compare one independently tested direct candidate.
Keep same other muscles, rig, and rendering entry point; no release."""
from pathlib import Path
import json,hashlib,shutil,sys
D=Path('../grid1400');P=Path('../grid2230/alpha5-payload');O=Path('../grid2230/direct-actual-payload');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
tag=sys.argv[1] if len(sys.argv)>1 else 'direct-guarded-guide2230-post';m=json.load(open(P/'manifest.json'));m['scope']=__doc__
rows=[]
for row in m['rows']:
 if row['kind'] in ['v59TrapUpper','v59TrapMiddle'] and row['mode']=='base':
  a=dict(row)
 elif row['kind'] in ['v60DeltMid','v60DeltPost'] and row['mode']=='candidate':
  a=dict(row);a['mode']='joint' if row['kind']=='v60DeltMid' else 'guard'
 else:continue
 if row['kind'] in ['v60DeltMid','v60DeltPost']:
  prev=json.load(open('research/20261231-2300/direct-combined-crease2300-parts.json'));expected=next(x for x in prev['rows']if x['id']==row['kind']);assert all(row[k]==expected[k]for k in ['decodedSHA','highSHA','lowSHA','facesSHA'])
 for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  f=P/row[k];assert H(f.read_bytes())==row[h];a[k]='combined-base-'+row[k];shutil.copyfile(f,O/a[k])
 rows.append(a)
assert len(rows)==4
Q=D/(tag+'-parts');q=json.load(open(Q/'receipt.json'));assert q['allShapeAndOwnersPassed'];c=json.load(open(Q/'contact-receipt2030.json'));assert not c['internalNew'] and not c['unresolved'];assert c['externalNew']<=1025
for a in q['rows']:
 k=a['id'];row=dict(mode='candidate',kind=k,vertices=a['childVertices'],faces=a['childFaces'],decodedSHA=a['decodedSHA'],releaseReady=False,diagnosticUnaccepted=True)
 for label,h,name in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  f=Q/f'{k}-{name}.bin';row[label]=f'direct-{k}-{name}.bin';row[h]=a[h];assert H(f.read_bytes())==a[h];shutil.copyfile(f,O/row[label])
 rows.append(row)
m['rows']=rows;(O/'manifest.json').write_text(json.dumps(m,indent=2));print('18 exact payload buffers, 6 independent meshes, baseline combined crease')
