"""Hash-bound actual payload for separately verified common-refine source
meshes at measured90. Ideal injectivity, actual decoded contact and visual
acceptance remain separate."""
from pathlib import Path
import json,gzip,hashlib
D=Path('../grid1200');R=Path('research/20261231-1200');O=D/'actual-commonrefine12';O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
rig=next(x['meta']['bones']for x in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']if x['angle']==90)
rows=[]
for m in ['fixed','slide']:
 label=f'commonrefine-{m}-h12-p000-w2.5-part';p=D/label;q=json.load(open(p/'receipt.json'));e=json.load(open(R/(label+'-receipt.json')))
 for k in ['sourceSHA','facesSHA','parentSHA','decodedSHA','highSHA','lowSHA','sourceMmSHA','vertices','childFaces','edgeViolations','areaViolations']:assert q[k]==e[k],(m,k)
 assert q['ownerFloat32Exact']and q['allSourceSeamsDecodedExact']and q['exactSourceChildTetraCoverage']and q['allMaterialChildCellsCovered']and not(q['edgeViolations']or q['areaViolations'])
 f=p/f'{m}-faces.bin';b=f.read_bytes();assert H(b)==q['facesSHA'];out=O/'lat.u32'
 if out.exists():assert out.read_bytes()==b
 else:out.write_bytes(b)
 row={'angle':90,'mode':m,'kind':'lat','f':'lat.u32','fSHA':q['facesSHA'],'vertices':q['vertices'],'faces':q['childFaces'],'decodedSHA':q['decodedSHA']}
 for k,t in [('hi','highSHA'),('lo','lowSHA')]:
  f=p/f'{m}-{k}.bin';b=f.read_bytes();assert H(b)==q[t];n=f'90-{m}-{k}.bin';(O/n).write_bytes(b);row[k]=n;row[t]=q[t]
 rows.append(row)
(O/'manifest.json').write_text(json.dumps({'scope':'Research only common-map 90 degree fixed and guarded slide actual appearance; no release/contact/device acceptance.','poses':{'90':{'angle':90,'bones':rig}},'rows':rows,'sequence':[90,90],'altAngles':[90],'guardAngle':60,'modes':['fixed','slide'],'releaseReady':False},indent=2))
