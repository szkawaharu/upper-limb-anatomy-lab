"""Prepare hash-verified tangent-step paired sampled actual display.
Both sampled whole-bone/muscle contacts remain rejected."""
from pathlib import Path
import json,gzip,hashlib
D=Path('../grid1000/coupled1030');R=Path('research/20261231-1030');O=Path('../grid1000/actual-tangent-display');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
rig=next(x['meta']['bones']for x in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']if x['angle']==90)
rows=[]
for m in ['fixed','slide']:
 label=f'tangent12-{m}-w0.01-g0.3';p=D/(label+'-part');q=json.load(open(p/'receipt.json'));e=json.load(open(R/(label+'-exact-receipt.json')))
 for k in ['facesSHA','parentSHA','decodedSHA','highSHA','lowSHA','sourceMmSHA','vertices','childFaces','edgeViolations','areaViolations']:assert q[k]==e[k],(m,k)
 assert q['ownerFloat32Exact'] and q['allSourceSeamsDecodedExact'] and q['exactSourceChildTetraCoverage'] and q['allMaterialChildCellsCovered']
 f=p/f'{m}-faces.bin';assert H(f.read_bytes())==q['facesSHA'];(O/'lat.u32').write_bytes(f.read_bytes())
 row={'angle':90,'mode':m,'kind':'lat','f':'lat.u32','fSHA':q['facesSHA'],'vertices':q['vertices'],'faces':q['childFaces'],'decodedSHA':q['decodedSHA']}
 for k,t in [('hi','highSHA'),('lo','lowSHA')]:
  f=p/f'{m}-{k}.bin';b=f.read_bytes();assert H(b)==q[t];n=f'90-{m}-{k}.bin';(O/n).write_bytes(b);row[k]=n;row[t]=q[t]
 rows.append(row)
(O/'manifest.json').write_text(json.dumps({'scope':'Research only, contact-rejected tangent paired diagnostic at actual 90°','poses':{'90':{'angle':90,'bones':rig}},'rows':rows,'sequence':[90,90],'altAngles':[90],'guardAngle':60,'modes':['fixed','slide'],'releaseReady':False},indent=2))
