"""Independent comparison of actual shoulder gain matrix and matching touch screenshots.
Original 160px cap versus conditionally guarded research-only redistributed cap; source artifacts SHA locked by workflow.
"""
from pathlib import Path as P
import json,hashlib,numpy as np
from PIL import Image
D0=P('recovery1229-0430/matrix');D1=P('recovery1229-0930/gainGuard');OUT=P('recovery1229-0930/gainGuardInd');OUT.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
D0=next(p.parent for p in D0.rglob('receipt.json'));D1=next(p.parent for p in D1.rglob('receipt.json'))
r0=json.load(open(D0/'receipt.json'));r1=json.load(open(D1/'receipt.json'));assert r0['complete'] and r0['numericGood'] and r0['touchGood'] and r1['complete'] and r1['numericGood'] and r1['touchGood']
def key(x):return (x['side'],x['elev'],x['plane'],tuple(x['origin']),tuple(x['d']))
def dist(a,b):
 a=np.asarray(a);b=np.asarray(b);assert len(a)==len(b)
 q=lambda x:[float(t) for t in np.quantile(x,[0,.5,.95,1])]
 return {'n':len(a),'beforeMinMedianP95Max':q(a),'afterMinMedianP95Max':q(b),'improved':int((b<a).sum()),'worsened':int((b>a).sum()),'unchanged':int((b==a).sum()),'largestWorse':float(np.maximum(b-a,0).max()) if len(a)else 0}
res=[];touch=[]
for old,new in zip(r0['profiles'],r1['profiles']):
 assert old['profile']==new['profile'];profile=old['profile'];M=[]
 for d,r in [(D0,old),(D1,new)]:
  b=(d/r['matrix']['file']).read_bytes();assert H(b)==r['matrix']['sha'];z=json.loads(b);assert z['count']==1512 and not z['fail'];assert len({key(x)for x in z['rows']})==1512;M.append({key(x):x for x in z['rows']})
 A,B=M;assert set(A)==set(B);pairs=[(A[k],B[k])for k in A];c=[];edge=[];delta=[]
 for a,b in pairs:
  assert all(a['checks'].values()) and all(b['checks'].values());assert a['old']==b['old'] and a['cap']==b['cap'] and a['mode']==b['mode'] and a['primary']==b['primary'] and a['range']==b['range']
  assert a['maxStepCap']==b['previousCapMaxStep'] and a['maxPlaneCap']==b['previousCapMaxPlane'];assert a['oldAngles']==b['oldAngles']
  assert a['positiveEnd']['final']==b['positiveEnd']['final'] and a['negativeEnd']['final']==b['negativeEnd']['final']
  if a['old']<=160+1e-9:
   assert a['capAngles']==b['capAngles'] and a['maxStepCap']==b['maxStepCap'] and a['maxPlaneCap']==b['maxPlaneCap'];edge.append((a,b))
  else:
   c.append((a,b));delta.append(np.max(np.abs(np.asarray(a['capAngles'])-np.asarray(b['capAngles'])),axis=0).tolist())
 assert len(edge)==504 and len(c)==1008
 z={'profile':profile,'edgeExact':len(edge),'changedCap':len(c),'elevation':dist([a['maxStepCap']for a,b in c],[b['maxStepCap']for a,b in c]),'plane':dist([a['maxPlaneCap']for a,b in c],[b['maxPlaneCap']for a,b in c]),'maxSampleAngleDifference':np.max(delta,axis=0).tolist()}
 times=np.asarray([b['gainGuardMs']for a,b in c]);decisions=[x for a,b in c for x in b['gainGuardDecisions']];z['discreteGuardOnlyMs']=[float(x)for x in np.quantile(times,[0,.5,.95,1])];z['branchesMeasured']=len(decisions);z['branchesKept']=sum(x['kept']for x in decisions);z['branchesReverted']=len(decisions)-z['branchesKept'];assert z['elevation']['worsened']==0 and z['plane']['worsened']==0
 res.append(z);print('GAIN_INDEPENDENT',json.dumps(z),flush=True)
 assert len(old['touch'])==len(new['touch'])==6
 for a,b in zip(old['touch'],new['touch']):
  assert a['scenario']==b['scenario'] and a['reachable'] and b['reachable'] and all(a['checks'].values()) and all(b['checks'].values())
  assert b['after']['actual']==b['after']['requested']==b['after']['pose']['elev'];assert b['after']['visible']==17 and not b['after']['auto'] and not b['after']['protect']
  for row in [a,b]:
   assert any(e['event']=='pointerup'and e['trusted']and e['type']=='touch'for e in row['trace']['events'])
  name=profile.replace(' ','-')+'-'+a['scenario']+'.png';i0=np.array(Image.open(D0/name).convert('RGB'));i1=np.array(Image.open(D1/name).convert('RGB'));assert i0.shape==i1.shape
  cameraExact=a['after']['camera']==b['after']['camera'];poseExact=a['after']['pose']==b['after']['pose'];npix=int(np.any(i0!=i1,axis=2).sum())
  touch.append({'profile':profile,'scenario':a['scenario'],'beforePose':[a['before']['pose']['elev'],a['before']['pose']['plane']],'oldAfter':[a['after']['pose']['elev'],a['after']['pose']['plane']],'newAfter':[b['after']['pose']['elev'],b['after']['pose']['plane']],'cameraExact':cameraExact,'poseExact':poseExact,'changedPixels':npix,'shape':list(i0.shape),'oldPngSHA':H((D0/name).read_bytes()),'newPngSHA':H((D1/name).read_bytes()),'oldTrustedTouchEvents':sum(e['trusted']and e['type']=='touch'for e in a['trace']['events']),'newTrustedTouchEvents':sum(e['trusted']and e['type']=='touch'for e in b['trace']['events']),'oldIntermediate':[l['requested']for l in a['trace']['locks']],'newIntermediate':[l['requested']for l in b['trace']['locks']]})
  print('TOUCH_INDEPENDENT',json.dumps(touch[-1]),flush=True)
report={'scope':'Independent comparison of matching previous and current cap matrices and actual Chromium emulated touch endpoint images; not a physical device test. Angle change per CSS pixel only, no rendering latency claim.','profiles':res,'touch':touch,'matrixMatches':3024,'touchCount':12,'releaseReady':False};(OUT/'receipt.json').write_text(json.dumps(report,indent=2));print('RESULT',json.dumps({'profiles':res,'touchCount':len(touch),'pixelExact':sum(x['changedPixels']==0 for x in touch),'poseExact':sum(x['poseExact']for x in touch),'cameraExact':sum(x['cameraExact']for x in touch)}),flush=True)

