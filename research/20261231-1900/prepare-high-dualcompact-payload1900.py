from pathlib import Path
import json,hashlib,shutil
D=Path('../grid1400');O=D/'actual-high-dualcompact1900';O.mkdir(exist_ok=True);m=json.load(open('research/20261231-1900/high-dualcompact-manifest1900.json'));H=lambda b:hashlib.sha256(b).hexdigest()
u='upper135-local-h6-transfer1800';t='middle-high-a135-h4-1830-nestedguard-localbone1830-dense2-near1830-bonefix1830-half'
for row,tag,k in zip(m['rows'],[u,t,u+'-compact1900',t+'-compact1900'],['trap','middle','trap','middle']):
 P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0 and q['decodedSHA']==row['decodedSHA']
 for name,field,src in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  f=P/f'{k}-{src}.bin';assert H(f.read_bytes())==row[field];shutil.copy(f,O/row[name])
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('12 exact payload buffers, all manifest hashes')
