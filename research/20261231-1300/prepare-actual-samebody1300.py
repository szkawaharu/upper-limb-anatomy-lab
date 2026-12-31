"""Exact candidate payload for actual same-body LAT + separate native
serratus at measured90. Original source, owner proxy, shape certificates
checked; other contact and device remain independent, no release."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
L=Path('../grid1200');O=Path('../grid1300');D=Path('research/20261231-1300');P=O/'actual-samebody';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
rig=next(a['meta']['bones']for a in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']if a['angle']==90)
def row(label,root,mode,kind):
 p=root/(label+'-part');q=json.load(open(p/'receipt.json'));ref=json.load(open((D if kind=='serratus'else Path('research/20261231-1230'))/(label+'-part-receipt.json')))
 for k in ['sourceSHA','facesSHA','parentSHA','decodedSHA','highSHA','lowSHA','sourceMmSHA','vertices','childFaces','edgeViolations','areaViolations']:assert q[k]==ref[k],(kind,k)
 assert q['ownerFloat32Exact']and q['allSourceSeamsDecodedExact']and q['exactSourceChildTetraCoverage']and q['allMaterialChildCellsCovered']and not(q['edgeViolations']or q['areaViolations'])
 f=p/f'{mode}-faces.bin';b=f.read_bytes();assert H(b)==q['facesSHA'];out=P/(kind+'.u32')
 if out.exists():assert out.read_bytes()==b
 else:out.write_bytes(b)
 o={'kind':kind,'angle':90,'mode':mode,'f':out.name,'fSHA':q['facesSHA'],'vertices':q['vertices'],'faces':q['childFaces'],'decodedSHA':q['decodedSHA']}
 for k,t in [('hi','highSHA'),('lo','lowSHA')]:
  b=(p/f'{mode}-{k}.bin').read_bytes();assert H(b)==q[t];n=f'{kind}-{mode}-{k}.bin';(P/n).write_bytes(b);o[k]=n;o[t]=q[t]
 return o
rows=[row('commoncoarsecover-'+m+'-h12-p000-w5',L,m,'lat')for m in ['fixed','slide']];serr=row('serratus-canonical-chart-h12',O,'serratus','serratus')
(P/'manifest.json').write_text(json.dumps({'scope':__doc__,'poses':{'90':{'angle':90,'bones':rig}},'rows':rows,'serratus':serr,'sequence':[90,90],'altAngles':[90],'guardAngle':60,'modes':['fixed','slide'],'releaseReady':False},indent=2))
