from pathlib import Path
import json,hashlib,shutil
D=Path('../grid1400');O=D/'actual-middle-high1830';O.mkdir(exist_ok=True)
m=json.load(open('research/20261231-1830/middle-high-actual-manifest1830.json'));H=lambda b:hashlib.sha256(b).hexdigest()
for r,t,k in zip(m['rows'],['upper135-local-h6-transfer1800','middle-high-a135-h16-1830-admm025trial','middle-high-a135-h16-1830-admm025trial-boneguard1830'],['trap','middle','middle']):
 P=D/(t+'-part');q=json.load(open(P/'receipt.json'));assert q['ownerFloat32Exact'] and q['edgeViolations']==q['areaViolations']==0 and q['decodedSHA']==r['decodedSHA']
 for name,field,src in [('hi','highSHA','hi'),('lo','lowSHA','lo'),('f','facesSHA','faces')]:
  f=P/f'{k}-{src}.bin';assert H(f.read_bytes())==r[field];shutil.copy(f,O/r[name])
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('payload all nine exact identical to independently verified manifest')
