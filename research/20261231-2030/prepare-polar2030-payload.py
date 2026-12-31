from pathlib import Path
import json,hashlib,shutil,sys,copy
D=Path('../grid1400');P=D/'actual-middle-high4-1830';O=D/'actual-posterior-polar2030';O.mkdir(exist_ok=True);R=Path('research/20261231-2030');H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open('research/20261231-1900/deltpost135-actual-manifest1900.json'));m['scope']='Posterior deltoid previous adaptive guard and new contact-constrained proposal, same high135 stage and same exact trapezius payload; research only, wide is a rejected mixed-contact diagnostic.'
sel=json.load(open(R/'polar-selected2030.json'));seed=sel['seed'];candidate=sel['candidate'];wide=sel['diagnostic'];m['rows'].append(copy.deepcopy(next(r for r in m['rows']if r['mode']=='stockfit')));m['rows'][-1]['mode']='wide'
for row in m['rows']:
 if row['mode']=='base':
  for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
   f=P/row[k];assert H(f.read_bytes())==row[h];shutil.copyfile(f,O/row[k])
 else:
  mode,tag=('guard',seed)if row['mode']=='screw'else(('wide',wide)if row['mode']=='wide'else('screen',candidate))
  Q=D/(tag+'-part');q=json.load(open(Q/'receipt.json'));assert q['ownerFloat32Exact'] and q['edgeViolations']==q['areaViolations']==0
  exp=json.load(open(R/f'{mode}-part-receipt2030.json'));assert all(q[k]==exp[k]for k in ['decodedSHA','highSHA','lowSHA','facesSHA','sourceAtlasSHA','sourceFacesSHA','rawHumeralPins'])
  row.update(mode=mode,decodedSHA=q['decodedSHA'],vertices=q['childVertices'],faces=q['childFaces'],diagnosticRejectedByContact=(mode=='wide'),releaseReady=False)
  for k,h,b in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   f=Q/f'deltpost-{b}.bin';row[k]=f'{mode}-deltpost-{b}.bin';row[h]=q[h];assert H(f.read_bytes())==row[h];shutil.copyfile(f,O/row[k])
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('15 exact payload buffers, one explicitly rejected diagnostic')
