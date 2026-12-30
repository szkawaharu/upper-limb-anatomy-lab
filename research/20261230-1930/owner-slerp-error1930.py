"""Observed endpoint owner errors and conservative SLERP interpolation
error bound for the ideal linear sampled owner path versus continuous
bone rigid interpolant with linear translation. Quantifies, not waives,
nonzero between-pose attachment error; not actual nonlinear app path."""
from pathlib import Path
import json,hashlib,numpy as np
from scipy.spatial.transform import Rotation
D=Path('work1930interp');P=Path('/tmp/native-lat-field0200');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();manifest=json.load(open(P/'manifest.json'));rig=json.load(open('work1830/rig-refine-bones1830.json'))
def rd(k):
 r=manifest['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
P0=rd('sourceFloat32');pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
poses={.8125:'work1830vertex/tent-pose-0.8125',.828125:'work1930mid/prism-pose-0.828125',.84375:'work1900higher/tent-pose-0.84375'}
rows=[]
for a,b in [(.8125,.828125),(.828125,.84375)]:
 for m in ['fixed','slide']:
  p=[]
  for t in [a,b]:
   f=Path(poses[t]);r=json.load(open(f/f'{m}-split.json'));raw=(f/f'{m}-decoded.bin').read_bytes();assert H(raw)==r['decodedSHA'];p.append(np.frombuffer(raw,'<f8').reshape(-1,3)[pins])
  for o,k in [(0,'stationary'),(1,'scapula'),(2,'humerus')]:
   if m=='slide' and o==1:continue
   ii=owners==o;v=P0[pins[ii]].astype(float);rs=[rig[f'{t:g}'].get(k,identity)for t in [a,b]];assert rs[0]['rest']==rs[1]['rest'];rots=[Rotation.from_quat(r['q'])for r in rs];pivot=np.array(rs[0]['rest']);expected=[rot.apply(v-pivot)+np.array(r['p'])for r,rot in zip(rs,rots)]
   e=max(float(np.linalg.norm(p[j][ii]-expected[j],axis=1).max(initial=0))/s for j in range(2))
   theta=float((rots[0].inv()*rots[1]).magnitude())+1e-12
   radius=float(np.linalg.norm(v-pivot,axis=1).max(initial=0))/s
   error=e+theta*theta*radius/8+1e-9
   rows.append({'mode':m,'interval':[a,b],'ownerGroup':k,'count':int(ii.sum()),'endpointMaxErrorMm':e,'slerpRotationUpperRad':theta,'sourceRadiusUpperMm':radius,'storedLinearVsRigidInterpolantUpperMm':error})
r={'scope':__doc__,'rows':rows,'maxUpperMm':max(x['storedLinearVsRigidInterpolantUpperMm']for x in rows),'exactContinuumOwnerAttachment':False,'releaseReady':False};(D/'owner-slerp-error1930.json').write_text(json.dumps(r,indent=2));print(r['maxUpperMm'])
