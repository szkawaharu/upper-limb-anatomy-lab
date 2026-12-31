"""Prepare actual same-body research-only visual candidate, not a release."""
from pathlib import Path
import json,gzip,hashlib,shutil
D=Path('../grid1000');R=Path('research/20261231-1000');O=D/'actual-display';O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));assert r['allPassed'];rig=next(x['meta']['bones']for x in r['poses']if x['angle']==90)
expected=json.load(open(R/'expected-actual1000.json'));rows=[]
for m in ['fixed','slide']:
 p=D/f'part90-{m}';q=json.load(open(p/'receipt.json'));e=next(x for x in expected['rows']if x['mode']==m)
 for k in ['facesSHA','parentSHA','decodedSHA','highSHA','lowSHA','sourceMmSHA','vertices','childFaces','edgeViolations','areaViolations']:assert q[k]==e[k],(m,k,q[k],e[k])
 assert q['ownerFloat32Exact'] and q['allSourceSeamsDecodedExact'] and q['exactSourceChildTetraCoverage'] and q['allMaterialChildCellsCovered']
 f=p/f'{m}-faces.bin';assert H(f.read_bytes())==q['facesSHA'];(O/'lat.u32').write_bytes(f.read_bytes())
 row={'angle':90,'mode':m,'kind':'lat','f':'lat.u32','fSHA':q['facesSHA'],'vertices':q['vertices'],'faces':q['childFaces'],'decodedSHA':q['decodedSHA']}
 for k,t in [('hi','highSHA'),('lo','lowSHA')]:
  f=p/f'{m}-{k}.bin';b=f.read_bytes();assert H(b)==q[t];n=f'90-{m}-{k}.bin';(O/n).write_bytes(b);row[k]=n;row[t]=q[t]
 rows.append(row)
(O/'manifest.json').write_text(json.dumps({'scope':'Research-only sampled 90 degree component chart, known bone/contact blockers; not release.','poses':{'90':{'angle':90,'bones':rig}},'rows':rows,'sequence':[90,90],'altAngles':[90],'guardAngle':60,'modes':['fixed','slide'],'releaseReady':False},indent=2))
