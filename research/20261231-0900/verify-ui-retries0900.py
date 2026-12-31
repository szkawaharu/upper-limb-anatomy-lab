"""Independent raw RGBA and state comparison across first partial and retry
real browser artifacts, including failed/partial test cases. Never count
missing scenario/device as a pass."""
from pathlib import Path
from PIL import Image
import numpy as np,json,hashlib,gzip
D=Path('work0900');O=D/'results';O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
def read(d):
 p=d/'receipt.json'
 if not p.exists():return None
 r=json.loads(p.read_text());(O/(d.name+'-receipt.json.gz')).write_bytes(gzip.compress(p.read_bytes(),mtime=0));return r
def image(d,name,cap):
 if not cap:return None
 p=d/(name+'.png');assert p.exists(),p;im=np.array(Image.open(p).convert('RGBA'));assert H(im[::-1].tobytes())==cap['sha']and cap['err']==0;return im
def diff(a,b):
 if a is None or b is None:return None
 if a.shape!=b.shape:return {'shapeMismatch':[list(a.shape),list(b.shape)]}
 d=np.abs(a.astype(np.int16)-b.astype(np.int16));return {'pixelsDifferent':int(np.any(d,2).sum()),'maxChannelDiff':int(d.max(initial=0)),'exact':bool(not d.any())}
hold=[]
for p in ['iPhone','iPad']:
 base=D/('hold-base-'+p);cand=D/('hold-candidate-'+p);r=read(base);c=read(cand)
 if r is None or c is None:continue
 a={z['scenario']:z for z in r['rows']};b={z['scenario']:z for z in c['rows']};name=r['rows'][0]['profile'];im={}
 for mode,d,rows in [('base',base,a),('candidate',cand,b)]:
  for s,z in rows.items():im[mode,s]=image(d,name.replace(' ','-')+'-'+mode+'-'+s,z.get('cap'))
 out={'profile':name,'baseComplete':bool(r.get('complete')),'candidateComplete':bool(c.get('complete')),'candidateScenarios':list(b),'comparisons':[]}
 for s in a.keys()&b.keys():
  x,y=a[s],b[s];out['comparisons'].append({'scenario':s,'basePose':[x['after']['actual'],x['after']['plane']],'candidatePose':[y['after']['actual'],y['after']['plane']],'baseYawDelta':x['after']['camera']['yaw']-x['before']['camera']['yaw'],'candidateYawDelta':y['after']['camera']['yaw']-y['before']['camera']['yaw'],'baseCamera':x['after']['camera'],'candidateCamera':y['after']['camera'],'poseExact':x['after']['pose']==y['after']['pose'],'cameraExact':x['after']['camera']==y['after']['camera'],'pixels':diff(im.get(('base',s)),im.get(('candidate',s))),'candidateJitterPending':y['jitterPending'],'candidateNoStalePointers':not (y['after']['pointers']or y['after']['hold']or y['after']['direct'])})
 if 'clean'in b and 'jitter'in b:
  x,y=b['clean'],b['jitter'];out['candidateJitterVsClean']={'poseExact':x['after']['pose']==y['after']['pose'],'cameraExact':x['after']['camera']==y['after']['camera'],'pixels':diff(im.get(('candidate','clean')),im.get(('candidate','jitter'))),'heldCameraExact':y['held']['camera']==y['before']['camera'],'trustedJitterPending':y['jitterPending'],'heldOrigin':y['held']['direct']['origin']}
 hold.append(out);print('HOLD',name,json.dumps(out['candidateJitterVsClean']if 'candidateJitterVsClean'in out else out['candidateScenarios']),flush=True)
if hold:(O/'hold-retry-proof0900.json').write_text(json.dumps({'scope':'Independent raw RGBA and same routed actual browser state. Candidate emulated trusted touch; no physical iPhone or public release. First base partial because observer head assertion, later candidate retry separate.', 'rows':hold,'releaseReady':False},indent=2))
tail=[]
for browser in ['chromium','webkit']:
 dirs=[('base',D/('tail-base-'+browser)),('base',D/('tail-retry-'+browser+'-base')),('candidate',D/('tail-retry-'+browser+'-candidate'))];rows={};imgs={};meta=[]
 for mode,d in dirs:
  r=read(d)
  if not r:continue
  meta.append({'directory':d.name,'complete':bool(r.get('complete')),'scenarios':[x['scenario']for x in r['rows']]})
  for z in r['rows']:
   k=(mode,z['scenario']);assert k not in rows;k2=z['scenario'];rows[k]=z;imgs[k]=image(d,browser+'-'+mode+'-'+k2,z['cap'])
 if not rows:continue
 out={'browser':browser,'runs':meta,'comparisons':[],'candidateTailVsDelivered':[],'duplicates':[]}
 for mode,s in rows:
  z=rows[mode,s];out['duplicates'].append({'mode':mode,'scenario':s,'extraFinish':z['duplicateAfter']['finishes']-z['duplicateBefore']['finishes'],'extraRender':z['duplicateAfter']['renders']-z['duplicateBefore']['renders']})
  if mode!='base'or ('candidate',s)not in rows:continue
  a,b=z,rows['candidate',s];out['comparisons'].append({'scenario':s,'baseTailOnly':a['tailOnly'],'candidateTailOnly':b['tailOnly'],'baseYawDelta':a['after']['camera']['yaw']-a['before']['camera']['yaw'],'candidateYawDelta':b['after']['camera']['yaw']-b['before']['camera']['yaw'],'baseNeckDelta':a['after']['neck']-a['before']['neck'],'candidateNeckDelta':b['after']['neck']-b['before']['neck'],'poseExact':a['after']['pose']==b['after']['pose'],'cameraExact':a['after']['camera']==b['after']['camera'],'neckExact':a['after']['neck']==b['after']['neck'],'pixels':diff(imgs[mode,s],imgs['candidate',s])})
 for kind in ['camera','head']:
  a=rows.get(('candidate',kind+'Delivered'));b=rows.get(('candidate',kind+'Tail'))
  if a and b:out['candidateTailVsDelivered'].append({'kind':kind,'tailOnly':b['tailOnly'],'poseExact':a['after']['pose']==b['after']['pose'],'cameraExact':a['after']['camera']==b['after']['camera'],'neckExact':a['after']['neck']==b['after']['neck'],'pixels':diff(imgs['candidate',kind+'Delivered'],imgs['candidate',kind+'Tail'])})
 tail.append(out);print('TAIL',browser,out['candidateTailVsDelivered'],flush=True)
if tail:(O/'tail-retry-proof0900.json').write_text(json.dumps({'scope':'Independent raw RGBA and actual input comparison, trusted Chromium touch/mouse and WebKit delivered mouse; no physical phone or release. Partial runs retained explicitly.', 'rows':tail,'releaseReady':False},indent=2))
