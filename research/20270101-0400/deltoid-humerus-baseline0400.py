"""Same 135° source whole-body candidate with closed exact lower, upper,
middle and baseline shared deltoids. No production or anatomy claim."""
from pathlib import Path
import json,hashlib
D=Path('../grid1400');G=Path('../grid0400');H=lambda b:hashlib.sha256(b).hexdigest()
q=json.load(open('../grid0130/deltoid-gap-neighbors0130.json'));a=q['neighbors'];P=D/'lower-scapula-gap-a0200-part';r=json.load(open(P/'receipt.json'));f={}
for key,n,typ,hs in [('source','source-original','<f8','sourceAtlasSHA'),('source-faces','source-faces','<u4','sourceFacesSHA'),('positions','decoded','<f8','decodedSHA'),('faces','faces','<u4','facesSHA'),('parents','parents','<u4','parentSHA')]:
 p=P/f'lower-{n}.bin';b=p.read_bytes();assert H(b)==r[hs];f[key]=dict(path=str(p),dtype=typ,hash=r[hs])
a=[x for x in a if x['muscle']!='v59TrapLower']+[dict(id='v59TrapLower_'+r['decodedSHA'][:12],muscle='v59TrapLower',angles=[135.],sourceUnits='atlas',files=f)];assert len(a)==17
(G/'deltoid-humerus-neighbors0400.json').write_text(json.dumps(dict(scope=__doc__,neighbors=a,releaseReady=False),indent=2))
for k in ['v60DeltMid','v60DeltPost']:
 (G/f'deltoid-humerus-{k}-neighbors0400.json').write_text(json.dumps(dict(scope=__doc__,neighbors=[x for x in a if x['muscle']!=k],releaseReady=False),indent=2))
 t=D/(f'deltoid-gap-base-{k}0130-part');alias=D/(f'deltoid-humerus-base-{k}0400-part');alias.mkdir(exist_ok=True)
 for p in t.iterdir():
  dst=alias/p.name
  if not dst.exists():dst.symlink_to(p.resolve())
