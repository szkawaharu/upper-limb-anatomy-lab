"""Compare fixed with signed-depth sliding proximity diagnostic, not release."""
from pathlib import Path
import json,hashlib,shutil
D=Path('../grid1000');orig=D/'actual-display';dest=D/'actual-guarded-display';dest.mkdir(exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
manifest=json.load(open(orig/'manifest.json'));manifest['scope']='90 degree fixed vs guarded signed-depth sliding proximity; contact rejected, research only'
fixed=next(x for x in manifest['rows']if x['mode']=='fixed'); slide=next(x for x in manifest['rows']if x['mode']=='slide')
for k in [fixed['f'],fixed['hi'],fixed['lo']]:shutil.copyfile(orig/k,dest/k)
p=D/'part90-guarded-slide';q=json.load(open(p/'receipt.json'));expected=json.load(open('research/20261231-1000/part90-guarded-slide-receipt1000.json'))
for k in ['facesSHA','parentSHA','decodedSHA','highSHA','lowSHA','sourceMmSHA','vertices','childFaces','edgeViolations','areaViolations']:assert q[k]==expected[k], k
assert q['ownerFloat32Exact'] and q['allSourceSeamsDecodedExact'] and q['exactSourceChildTetraCoverage'] and q['allMaterialChildCellsCovered']
assert H((dest/fixed['f']).read_bytes())==q['facesSHA']==fixed['fSHA']
for k,t in [('hi','highSHA'),('lo','lowSHA')]:
 b=(p/f'slide-{k}.bin').read_bytes();assert H(b)==q[t];(dest/slide[k]).write_bytes(b);slide[t]=q[t]
slide['decodedSHA']=q['decodedSHA'];slide['kind']='lat';slide['model']='guarded-slide';manifest['rows']=[fixed,slide]
(dest/'manifest.json').write_text(json.dumps(manifest,indent=2));print('Prepared independently checked guarded slide payload')
