"""Verified same rig candidate two deltoid neighbors with exact lower,
upper, middle, and unchanged stock remaining muscle geometry."""
from pathlib import Path
import json,hashlib
D=Path('../grid1400');G=Path('../grid0400');H=lambda b:hashlib.sha256(b).hexdigest()
tag='deltoid-humerus-clearance-b0400';P=D/(tag+'-parts');q=json.load(open(P/'receipt.json'));assert q['allShapeAndOwnersPassed']
a=json.load(open(G/'deltoid-humerus-neighbors0400.json'))['neighbors'];rows=[]
for x in a:
 k=x['muscle']
 if k not in ['v60DeltMid','v60DeltPost']:rows.append(x);continue
 t=next(v for v in q['rows']if v['id']==k);f={}
 for key,fn,typ,h in [('source','source-original','<f8','sourceWorldOrMmSHA'),('source-faces','source-faces','<u4','sourceFacesSHA'),('positions','decoded','<f8','decodedSHA'),('faces','faces','<u4','facesSHA'),('parents','parents','<u4','parentSHA')]:
  p=P/f'{k}-{fn}.bin';assert H(p.read_bytes())==t[h];f[key]=dict(path=str(p),dtype=typ,hash=t[h])
 assert f['source']['hash']==x['files']['source']['hash']and f['source-faces']['hash']==x['files']['source-faces']['hash']
 # Stable IDs for comparison of same original parents; current position SHA changes.
 rows.append(dict(id=x['id'],muscle=k,angles=[135.],files=f,sourceUnits=t['sourceUnits']))
 alias=D/(f'deltoid-humerus-clearance-b-{k}0400-part');alias.mkdir(exist_ok=True);d=dict(t,sourceAtlasSHA=t['sourceWorldOrMmSHA'])
 for fn in ['decoded','faces','parents','source-original','source-faces','source-mm']:
  p=alias/('middle-'+fn+'.bin');p.symlink_to((P/(k+'-'+fn+'.bin')).resolve()) if not p.exists() else None
 (alias/'receipt.json').write_text(json.dumps(d))
for k in ['v60DeltMid','v60DeltPost']:
 (G/f'deltoid-humerus-clearance-b-{k}-neighbors0400.json').write_text(json.dumps(dict(neighbors=[x for x in rows if x['muscle']!=k],scope=__doc__,releaseReady=False),indent=2))
