from pathlib import Path
import json,hashlib,shutil,sys
D=Path('../grid1400');P=D/'actual-middle-high4-1830';O=D/'actual-posterior-screen1930';O.mkdir(exist_ok=True);R=Path('research/20261231-1930');H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open('research/20261231-1900/deltpost135-actual-manifest1900.json'));m['scope']='Posterior deltoid previous dense guard and new independently backtracked screen guard, same high135 stage and same exact trapezius payload; research only.'
seed='deltpost-a135-h12-mix0.25-1900-stockguard1900'
for row in m['rows']:
 if row['mode']=='base':
  for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
   f=P/row[k];assert H(f.read_bytes())==row[h];shutil.copyfile(f,O/row[k])
 else:
  mode,tag=('guard',seed)if row['mode']=='screw'else('screen',seed+'-screen1930-backtrack90')
  Q=D/(tag+'-part');q=json.load(open(Q/'receipt.json'));assert q['ownerFloat32Exact'] and q['edgeViolations']==q['areaViolations']==0
  exp=json.load(open(R/f'{mode}-part-receipt1930.json'));assert all(q[k]==exp[k]for k in ['decodedSHA','highSHA','lowSHA','facesSHA','sourceAtlasSHA','sourceFacesSHA','rawHumeralPins'])
  row.update(mode=mode,decodedSHA=q['decodedSHA'],vertices=q['childVertices'],faces=q['childFaces'])
  for k,h,b in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   f=Q/f'deltpost-{b}.bin';row[k]=f'{mode}-deltpost-{b}.bin';row[h]=q[h];assert H(f.read_bytes())==row[h];shutil.copyfile(f,O/row[k])
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('12 exact payload buffers')
