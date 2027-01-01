"""Same measured135 native body, exact upper patch held constant, middle
original H4/H2, re-cut unchanged baseline, separate local candidate(s).
No geometry or production change in renderer."""
from pathlib import Path
import hashlib,json,sys
P=Path('../grid0930/d3');D=Path('../grid1400');Q=Path('research/20270101-1000');O=Path('../grid1000/middle-payload');O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
old=json.load(open(P/'manifest.json'));assert old==json.load(open('research/20270101-0630/middle-crease-d3-payload-manifest0630.json'))
um=Path('../grid1000/sparse-payload');manifest=json.load(open(um/'manifest.json'));assert manifest==json.load(open(Q/'sparse-payload-manifest1000.json'))
m={'scope':__doc__,'rig':old['rig'],'rows':[],'releaseReady':False}
u=manifest['rows'][0];assert u['mode']=='lip100135'and u['kind']=='v59TrapUpper'
for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
 b=(um/u[k]).read_bytes();assert H(b)==u[h];(O/u[k]).write_bytes(b)
m['rows'].append(u)
r=next(x for x in old['rows']if x['kind']=='v59TrapMiddle'and x['mode']=='raw135')
for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
 b=(P/r[k]).read_bytes();assert H(b)==r[h];(O/r[k]).write_bytes(b)
m['rows'].append(r)
for tag,mode in [('middle-shoulder-h2-base1000','middle-refined135')]+[(a,'middle-trial'+str(i+1)+'135')for i,a in enumerate(sys.argv[1:])]:
 p=D/(tag+'-part');r=json.load(open(p/'receipt.json'));q=json.load(open(Q/(tag+'-part-receipt.json')))
 for k in ['sourceSHA','sourceFacesSHA','sourceMmSHA','facesSHA','parentSHA','highSHA','lowSHA','decodedSHA','ownerFloat32Exact','virtualOwnerFloat32Exact','edgeViolations','areaViolations','changedPriorDecodedVertices']:assert r[k]==q[k],(tag,k)
 assert r['ownerFloat32Exact']and r['virtualOwnerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
 rr=dict(kind='v59TrapMiddle',mode=mode,vertices=r['vertices'],faces=r['childFaces'],decodedSHA=r['decodedSHA'],validAngles=[135],releaseReady=False)
 for k,h,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  a=(p/f'middle-{fn}.bin').read_bytes();assert H(a)==r[h];name=mode+'-'+fn+'.bin';(O/name).write_bytes(a);rr[k]=name;rr[h]=r[h]
 m['rows'].append(rr)
(O/'manifest.json').write_text(json.dumps(m,indent=2));expected=Q/'middle-shoulder-payload-manifest1000.json'
if expected.exists():assert json.load(open(expected))==m
print([(r['kind'],r['mode'],r['faces'],r['decodedSHA'])for r in m['rows']])
