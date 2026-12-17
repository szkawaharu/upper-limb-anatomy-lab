"""Keep static appearance, actual touch branch choice, and continuous geometry separate."""
import json,sys,numpy as np
from hashlib import sha256
from pathlib import Path
from PIL import Image
read=lambda p:json.loads(Path(p).read_text())
H=lambda p:sha256(Path(p).read_bytes()).hexdigest()
geo=Path('e24-plane64-candidate/independent/summary.json')
g=read(geo)
assert g['allThreeGeometryChecksPassed'] and g['plane']==64 and not g['releaseEligible']
base=Path('e24-plane64-ordinary-baseline')
baseline=read(base/'verified.json')
assert baseline['pose']==[24,64] and baseline['baselineOnly'] and not baseline['releaseEligible']
if '--stationary' in sys.argv:
 p=Path('e24-plane64-stationary-compare'); f=p/'frames.json'; s=read(p/'summary.json')
 assert not s['baselineOnly'] and not s['releaseEligible'] and s['geometrySha256']==H(geo) and s['framesSha256']==H(f)
 rows=read(f);assert len(rows)==12 and s['frames']==12
 pairs={}
 for camera in ['back','oblique']:
  seq=[r for r in rows if r['view']==camera]
  assert [(r['e'],r['candidate']) for r in seq]==[(23,True),(24,False),(24,True),(24,False),(24,True),(23,True)]
  assert all(not r['readout']['diag']['enabled'] and not r['readout']['diag']['suppressed'] for r in seq)
  for l,r in [(0,5),(1,3),(2,4)]:
   assert seq[l]['bones']==seq[r]['bones'] and H(p/seq[l]['file'])==H(p/seq[r]['file'])
  a,b=seq[1:3]; assert a['bones']==b['bones'] and a['readout']['rightOtherMuscles']==b['readout']['rightOtherMuscles']
  [ref]=[q for q in baseline['views'] if q['camera']==camera]
  assert ref['pngSha256']==H(p/a['file'])
  box=(320,360,850,815)
  pixels=lambda f:np.asarray(Image.open(p/f).convert('RGB').crop(box),dtype=np.int16)
  n=int((np.abs(pixels(a['file'])-pixels(b['file'])).max(2)>20).sum())
  assert n>0
  pairs[camera]=dict(ordinarySha256=H(p/a['file']),candidateSha256=H(p/b['file']),sameBonesAndOtherMuscles=True,changedPixelsAbove20=n)
 v=dict(s,pose=[24,64],knownOrdinaryPngsMatched=True,returnSnapshotsExact=True,pairs=pairs)
else:
 p=Path('e24-plane64-trusted-nearby-touch');f=p/'frames.json';s=read(p/'summary.json')
 a,b=read(f)
 assert s['geometryReceipt']==H(geo) and s['sameTrace'] and not s['releaseEligible'] and s['candidateActiveFor']=='24,64'
 assert a['mode'] is False and b['mode'] is True and a['returnMatches'] and b['returnMatches']
 ev=a['events']; assert ev==b['events'] and len(ev)==16 and all(x['trusted'] and x['kind']=='touch' for x in ev)
 assert [x['type'] for x in ev]==['pointerdown']+['pointermove']*14+['pointerup']
 assert [ev[0]['x'],ev[0]['y']]==[115,301]
 dx=[2,3,4,5,6,7,8,7,6,5,4,3,2,0]
 assert [[e['x'],e['y']] for e in ev[1:-1]]==[[115+d,303 if d>=6 else 301] for d in dx]
 keys=[q['key'] for q in a['readouts']]
 assert keys==[q['key'] for q in b['readouts']] and keys.count('24,64')==7 and keys.count('23,66')==7
 assert all(x['readout']['bones']==y['readout']['bones'] for x,y in zip(a['readouts'],b['readouts']))
 [view]=[x for x in read(base/'frames.json') if x['view']=='back' and x['index']==0]
 for pair in (a,b):
  for q in pair['readouts']:
   r=q['readout']; k=q['key'];w=r['pose']
   assert r['drag']=={'side':'right','field':'elev'} and not w['diag']['suppressed'] and not w['diag']['enabled']
   assert w['axial']==0 and [w['elev'],w['plane']]==list(map(int,k.split(',')))
   if k=='24,64':
    for bone,orig in view['bones'].items():
     for prop,coord in orig.items():np.testing.assert_allclose(r['bones'][bone][prop],coord,atol=1e-8,rtol=0)
   if k=='23,66' or pair['mode']:
    assert w['observed'] and w['observed']['key']=='closed:'+k and w['diag']['rendered']
   else:assert w['observed'] is None and w['ordinaryTrapDrawn']
 assert (s['fallbackBeforeOnNewPose'],s['fallbackAfterOnNewPose'],s['renderSamplesAtNewPose'])==(7,0,7)
 v=dict(s,rawReadoutsSha256=H(f),trustAndSameBoneStatesIndependentlyRechecked=True,nativeAndStationaryPoseMatched=True)
(p/'verified.json').write_text(json.dumps(v,indent=2)+'\n')
print(json.dumps(v))
