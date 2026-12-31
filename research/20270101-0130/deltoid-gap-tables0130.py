"""Exact 135 actual neighbor table for gap-directed shared deltoid trial.
Current B upper and shoulder-B middle replace previous geometry; no source
identities altered. Build temporary self aliases for exact audit."""
from pathlib import Path
import json,hashlib
D=Path('../grid1400');G=Path('../grid0130');H=lambda b:hashlib.sha256(b).hexdigest()
a=json.load(open(G/'nine-B-upper-neighbors0130.json'))['neighbors'];a=[dict(x,angles=[135.])for x in a if 135. in x['angles'] and x['muscle']!='v59TrapMiddle']
def fieldrow(tag,prefix,muscle,units):
 P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));f={}
 for k,n,t,h in [('source',prefix+'-source-original.bin','<f8','sourceSHA' if prefix=='trap' else 'sourceAtlasSHA'),('source-faces',prefix+'-source-faces.bin','<u4','sourceFacesSHA'),('positions',prefix+'-decoded.bin','<f8','decodedSHA'),('faces',prefix+'-faces.bin','<u4','facesSHA'),('parents',prefix+'-parents.bin','<u4','parentSHA')]:
  p=P/n;assert H(p.read_bytes())==q[h];f[k]=dict(path=str(p),hash=q[h],dtype=t)
 return dict(id=muscle+'_'+f['positions']['hash'][:12],muscle=muscle,files=f,angles=[135.],sourceUnits=units)
a+=[fieldrow('upper-contact-h3-bidirectional-b0130','trap','v59TrapUpper','mm'),fieldrow('middle-shoulder-gap-b0130-hybrid','middle','v59TrapMiddle','atlas')]
assert len(a)==17
(G/'deltoid-gap-neighbors0130.json').write_text(json.dumps(dict(neighbors=a,scope=__doc__,releaseReady=False),indent=2))
tag='direct-broad-normal0000';P=D/(tag+'-parts');q=json.load(open(P/'receipt.json'));assert q['allShapeAndOwnersPassed']
for k in ['v60DeltMid','v60DeltPost']:
 t=next(x for x in q['rows']if x['id']==k);ref=next(x for x in a if x['muscle']==k);assert ref['files']['positions']['hash']==t['decodedSHA'] and ref['files']['faces']['hash']==t['facesSHA']
 alias=D/(f'deltoid-gap-base-{k}0130-part');alias.mkdir(exist_ok=True)
 d=dict(t,sourceAtlasSHA=t['sourceWorldOrMmSHA'])
 for fn in ['decoded','faces','parents','source-original','source-faces']:
  p=alias/('middle-'+fn+'.bin');p.symlink_to((P/(k+'-'+fn+'.bin')).resolve()) if not p.exists() else None
 (alias/'receipt.json').write_text(json.dumps(d))
 (G/f'deltoid-gap-{k}-neighbors0130.json').write_text(json.dumps(dict(neighbors=[x for x in a if x['muscle']!=k],scope=__doc__,releaseReady=False)))
