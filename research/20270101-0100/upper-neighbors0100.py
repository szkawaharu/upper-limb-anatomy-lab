"""Same displayed neighbor table excluding upper self and including exact
displayed H4 middle baseline (identical geometry at three anchors)."""
from pathlib import Path
import json,hashlib,numpy as np
D=Path('../grid1400');G=Path('../grid0100');n=json.load(open(G/'actual-neighbors0100.json'));n['neighbors']=[x for x in n['neighbors']if x['muscle']!='v59TrapUpper'];tag='middle-high-a135-h4-1830-nestedguard-localbone1830-dense2';P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
f={}
for k,fn,t,h in [('source','middle-source-original.bin','<f8','sourceAtlasSHA'),('source-faces','middle-source-faces.bin','<u4','sourceFacesSHA'),('positions','middle-decoded.bin','<f8','decodedSHA'),('faces','middle-faces.bin','<u4','facesSHA'),('parents','middle-parents.bin','<u4','parentSHA')]:
 p=P/fn; sha=H(p.read_bytes());assert sha==q[h];f[k]=dict(path=str(p),hash=sha,dtype=t)
mid=dict(id='v59TrapMiddle_'+f['positions']['hash'][:12],muscle='v59TrapMiddle',sourceUnits='atlas',files=f,angles=[134.5,134.75,135.]);n['neighbors'].append(mid);n['scope']=__doc__; (G/'upper-neighbors0100.json').write_text(json.dumps(n,indent=2))
# Existing actual upper self exact files, no duplication besides receipt.
u=next(x for x in json.load(open(G/'actual-neighbors0100.json'))['neighbors'] if x['muscle']=='v59TrapUpper');o=D/'upper-actual-baseline0100-part';o.mkdir(exist_ok=True)
receipt={}
for k,fn,h in [('source','trap-source-original.bin','sourceSHA'),('source-faces','trap-source-faces.bin','sourceFacesSHA'),('positions','trap-decoded.bin','decodedSHA'),('faces','trap-faces.bin','facesSHA'),('parents','trap-parents.bin','parentSHA')]:
 a=u['files'][k];p=Path(a['path']);assert H(p.read_bytes())==a['hash'];(o/fn).symlink_to(p.resolve()) if not(o/fn).exists() else None;receipt[h]=a['hash']
(o/'receipt.json').write_text(json.dumps(receipt))
