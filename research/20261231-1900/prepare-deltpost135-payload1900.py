from pathlib import Path
import json,hashlib,shutil
D=Path('../grid1400');P=D/'actual-middle-high4-1830';O=D/'actual-deltpost135-1900';O.mkdir(exist_ok=True);m=json.load(open('research/20261231-1900/deltpost135-actual-manifest1900.json'));H=lambda b:hashlib.sha256(b).hexdigest()
# Prior artifact from fixed verified run; check every consumed file against
# recorded SHA before use, not just the GitHub download metadata.
for row in m['rows']:
 if row['mode']=='base':
  for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
   f=P/row[k];assert H(f.read_bytes())==row[h];shutil.copy(f,O/row[k])
 else:
  tag='deltpost-a135-h12-mix'+('0.25'if row['mode']=='screw'else'0.85')+'-1900';Q=D/(tag+'-part');q=json.load(open(Q/'receipt.json'));assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0 and q['decodedSHA']==row['decodedSHA']
  for k,h,b in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
   f=Q/f'deltpost-{b}.bin';assert H(f.read_bytes())==row[h];shutil.copy(f,O/row[k])
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('12 exact payload buffers')
