"""Exact sampled-pose research payload (three per job). Same trap split
and source identities; no interpolation, release or physical claim."""
from pathlib import Path
import json,hashlib,shutil,sys
R=Path('research/20270101-0030');P=Path(sys.argv[1]);O=Path(sys.argv[2]);label=sys.argv[3];O.mkdir(parents=True,exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
groups={'A':[134.5,134.5625,134.625],'B':[134.6875,134.75,134.8125],'C':[134.875,134.9375,135.]};angles=groups[label];anchor=next(x for x in angles if x in [134.5,134.75,135]);anchorMode={134.5:'neighbor',134.75:'middle',135.:'candidate'}[anchor];mode=lambda a:'pose-'+str(a).replace('.','p')
def mode(a):return 'pose-'+format(a,'.10g').replace('.','p')
m=json.load(open(P/'manifest.json'));m['scope']=__doc__;rig=json.load(open(R/'measured-rig-grid0030.json'))['samples'];r={x['pose']['elev']:x['bones']for x in rig}
for a in angles:
 for k in ['scapula','clavicle']:assert r[a][k]==r[134.75][k]
m['rig']={format(a,'.10g'):r[a]for a in angles};rows=[]
for q in m['rows']:
 if q['mode'] not in ['base',anchorMode]:continue
 row=dict(q);row['mode']='base'if q['mode']=='base'else mode(anchor)
 for f,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  p=P/q[f];assert H(p.read_bytes())==q[h];shutil.copyfile(p,O/q[f])
 rows.append(row)
assert len(rows)==4
for a in angles:
 if a==anchor:continue
 tag='sample-'+str(a).replace('.','p')+'-0030';D=Path('../grid1400')/(tag+'-parts');nr=json.load(open(D/'receipt.json'));assert nr['angle']==a and nr['allShapeAndOwnersPassed'];c=json.load(open(D/'contact-receipt2030.json'));assert not c['internalNew']and not c['unresolved']
 for v in nr['rows']:
  k=v['id'];row=dict(mode=mode(a),kind=k,vertices=v['childVertices'],faces=v['childFaces'],decodedSHA=v['decodedSHA'],releaseReady=False,diagnosticUnaccepted=True)
  for f,h,name in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   p=D/f'{k}-{name}.bin';row[f]=mode(a)+'-'+k+'-'+name+'.bin';row[h]=v[h];assert H(p.read_bytes())==v[h];shutil.copyfile(p,O/row[f])
  rows.append(row)
assert len(rows)==8;m['rows']=rows;(O/'manifest.json').write_text(json.dumps(m,indent=2));print('exact grouped sampled payload',label,angles)
