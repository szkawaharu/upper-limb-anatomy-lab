"""Verify exact 135 rig, previous raw B topology and new unchanged-refined
baseline, separate candidate .5/1.0 local patches and same D3 middle.
Source field certificates are already tied to exact encoded bytes.
Visual diagnostic only (no production changes)."""
from pathlib import Path
import hashlib,json,shutil,sys
P=Path('../grid0930/d3');D=Path('../grid1400');Q=Path('research/20270101-0930');O=Path('../grid0930/lip-payload');O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
old=json.load(open(P/'manifest.json'));assert old==json.load(open('research/20270101-0630/middle-crease-d3-payload-manifest0630.json'))
m={'scope':__doc__,'rig':old['rig'],'rows':[],'releaseReady':False}
for r in old['rows']:
 if (r['kind'],r['mode']) not in [('v59TrapUpper','raw135'),('v59TrapMiddle','middle-clear135')]:continue
 for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  a=(P/r[k]).read_bytes();assert H(a)==r[h];(O/r[k]).write_bytes(a)
 m['rows'].append(r)
for tag,mode in [('upper-lip-h6-base0930','refined135'),('upper-lip-h6-050-0930','lip050135'),('upper-lip-h6-100-0930','lip100135')]:
 p=D/(tag+'-part');r=json.load(open(p/'receipt.json'));q=json.load(open(Q/(tag+'-part-receipt.json')))
 for k in ['sourceSHA','sourceFacesSHA','sourceMmSHA','facesSHA','parentSHA','highSHA','lowSHA','decodedSHA','ownerFloat32Exact','edgeViolations','areaViolations','changedPriorDecodedVertices']:assert r[k]==q[k],(tag,k)
 assert r['ownerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
 rr=dict(kind='v59TrapUpper',mode=mode,vertices=r['vertices'],faces=r['childFaces'],decodedSHA=r['decodedSHA'],validAngles=[135],releaseReady=False)
 for k,h,fn in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  a=(p/f'trap-{fn}.bin').read_bytes();assert H(a)==r[h];name=mode+'-'+fn+'.bin';(O/name).write_bytes(a);rr[k]=name;rr[h]=r[h]
 m['rows'].append(rr)
assert len(m['rows'])==5 and len({r['facesSHA']for r in m['rows']if r['mode'] in ['refined135','lip050135','lip100135']})==1
(O/'manifest.json').write_text(json.dumps(m,indent=2))
expected=Q/'lip-payload-manifest0930.json'
if expected.exists():assert json.load(open(expected))==m
print('verified payload',[(r['mode'],r['faces'],r['decodedSHA'])for r in m['rows']])
