from pathlib import Path
from hashlib import sha256
import json,numpy as np
from PIL import Image
p=Path('e24-recovery-stationary-compare'); g=Path('e24-return-recovery-candidate/independent/summary.json')
b=Path('e24-recovery-ordinary-baseline-pinned')
H=lambda p:sha256(Path(p).read_bytes()).hexdigest()
read=lambda f:json.loads(Path(f).read_text())
s=read(p/'summary.json')
assert not s['baselineOnly'] and not s['releaseEligible'] and s['geometrySha256']==H(g) and s['framesSha256']==H(p/'frames.json')
assert read(g)['allThreeGeometryChecksPassed']
a=read(p/'frames.json'); assert len(a)==12 and all(not x['readout']['diag']['suppressed'] and not x['readout']['diag']['enabled'] for x in a)
box=(320,360,850,815)
proof=[]
for view in ['back','oblique']:
 v=[r for r in a if r['view']==view]
 assert [(r['e'],r['candidate']) for r in v]==[(23,True),(24,False),(24,True),(24,False),(24,True),(23,True)]
 assert v[0]['bones']==v[-1]['bones'] and H(p/v[0]['file'])==H(p/v[-1]['file'])
 assert all(x['bones']==v[1]['bones'] and x['readout']['rightOtherMuscles']==v[1]['readout']['rightOtherMuscles'] for x in v[1:5])
 assert H(p/v[1]['file'])==H(p/v[3]['file'])==H(b/f'{view}-0.png')==H(b/f'{view}-1.png')
 assert H(p/v[2]['file'])==H(p/v[4]['file'])
 diff=lambda r:np.asarray(Image.open(p/r['file']).convert('RGB').crop(box),dtype='i2')
 pixels=int((np.abs(diff(v[1])-diff(v[2])).max(2)>20).sum())
 assert pixels>0
 proof.append(dict(view=view,originalSha256=H(p/v[1]['file']),candidateSha256=H(p/v[2]['file']),changedPixelsAbove20=pixels,equalBonesAndOtherVisibleMuscles=True))
out=dict(s,pose=[24,66],sameKnownBaselineImage=True,returnSnapshotsExact=True,proofs=proof)
(p/'verified.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))
