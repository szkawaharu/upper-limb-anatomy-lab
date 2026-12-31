from pathlib import Path
from PIL import Image
import numpy as np,json,hashlib,gzip
D=Path('work0900');O=D/'results';O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
def read(d):
 p=d/'receipt.json';assert p.exists();r=json.loads(p.read_text());(O/(d.name+'-receipt.json.gz')).write_bytes(gzip.compress(p.read_bytes(),mtime=0));return r
def image(d,name,cap):
 im=np.array(Image.open(d/(name+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==cap['sha'] and cap['err']==0;return im
hold=[]
for p in ['iPhone','iPad']:
 d=D/('hold-base-'+p);r=read(d);assert not r.get('complete');rows=r['rows'];assert len(rows)==7 and all(z['mode']=='base'for z in rows)
 name=rows[0]['profile'];screens={}
 for z in rows:
  if z.get('cap')is not None:screens[z['scenario']]=image(d,name.replace(' ','-')+'-base-'+z['scenario'],z['cap'])
 a,b=(next(z for z in rows if z['scenario']==s)for s in ['clean','jitter']);assert b['jitterPending']and b['held']['direct']['field']=='elev';assert a['after']['camera']==a['before']['camera'];delta=b['after']['camera']['yaw']-b['before']['camera']['yaw'];assert abs(abs(delta)-.04)<1e-8
 c=next(z for z in rows if z['scenario']=='camera');assert abs(abs(c['after']['camera']['yaw']-c['before']['camera']['yaw'])-.24)<1e-8 and c['after']['pose']==c['before']['pose']
 row={'profile':name,'rawFrames':len(screens),'actualScenarios':len(rows),'cleanPose':[a['after']['actual'],a['after']['plane']],'jitterPose':[b['after']['actual'],b['after']['plane']],'jitterYawDelta':delta,'jitterEventTrustedPending':b['jitterPending'],'cleanVsJitterPixelDifferent':int(np.any(screens['clean']!=screens['jitter'],2).sum()),'cameraSwipeYawDelta':c['after']['camera']['yaw']-c['before']['camera']['yaw'],'cancelYawDelta':next(z['after']['camera']['yaw']-z['before']['camera']['yaw']for z in rows if z['scenario']=='cancel'),'tapYawDelta':next(z['after']['camera']['yaw']-z['before']['camera']['yaw']for z in rows if z['scenario']=='tap')}
 hold.append(row);print(row,flush=True)
(O/'hold-baseline-proof0900.json').write_text(json.dumps({'scope':'Partial first CI, base displayed only, actual trusted emulated Chromium touch. Failure was test observer on head event, not candidate test. Source pose and raw pixels independently checked. No physical device.', 'rows':hold,'releaseReady':False},indent=2))
tail=[]
for browser in ['chromium','webkit']:
 d=D/('tail-base-'+browser);r=read(d);assert not r.get('complete');rows=r['rows'];assert len(rows)==(2 if browser=='chromium'else 1);im={}
 for z in rows:im[z['scenario']]=image(d,browser+'-base-'+z['scenario'],z['cap'])
 a=next(z for z in rows if z['scenario']=='cameraDelivered');assert abs(abs(a['after']['camera']['yaw']-a['before']['camera']['yaw'])-.28)<1e-8
 row={'browser':browser,'rawFrames':len(im),'normalCameraYawDelta':a['after']['camera']['yaw']-a['before']['camera']['yaw'],'duplicateFinishCount':a['duplicateAfter']['finishes']-a['duplicateBefore']['finishes']}
 if browser=='chromium':
  b=next(z for z in rows if z['scenario']=='cameraTail');assert b['tailOnly']and b['after']['camera']==b['before']['camera'];assert all(e['trusted']for e in b['trace']if e['kind']in ['pointerdown','pointerup']);row.update(tailOnly=True,tailCameraDelta=b['after']['camera']['yaw']-b['before']['camera']['yaw'],tailDuplicateFinish=b['duplicateAfter']['finishes']-b['duplicateBefore']['finishes'])
 tail.append(row);print(row,flush=True)
(O/'tail-baseline-proof0900.json').write_text(json.dumps({'scope':'Partial first CI, actual trusted mouse on stock/no-op/hold-slop baseline, candidate not run because observer head assertion. Tail lost in Chromium actual input; duplicate untracked finish in both. Raw frames independently verified. No physical device.','rows':tail,'releaseReady':False},indent=2))
