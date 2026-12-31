"""Consolidate measured finite-pose interguard2 evidence, fail closed on
missing or adverse test. Does NOT infer nonlinear contact continuum,
real-device operation, clinical validation or release."""
from pathlib import Path
import json,hashlib
G=Path('../grid0300');D=Path('../grid1400');O=Path('../grid0330');H=lambda b:hashlib.sha256(b).hexdigest()
angles=[134.5,134.5625,134.625,134.6875,134.75,134.8125,134.875,134.9375,135,171];rows=[]
for a in angles:
 t=f'lower-seam-intermediate-interguard2-a{a:.10g}-0330' if a<135 else f'lower-visible-seam-a{a:.10g}-interguard2-0330'
 r=dict(angle=a,tag=t,releaseReady=False);missing=[]
 def load(p,key):
  if not p.exists():missing.append(key);return None
  return json.load(open(p))
 q=load(D/(t+'-part')/'receipt.json','exactGeometry')
 p=load(G/(t+'-pairdiff0300.json'),'exactContacts')
 m=load(G/(t+'-recip-muscles0300.json'),'reciprocalMuscles')
 b=load(G/(t+'-bone-reciprocal0300.json'),'reciprocalBones');r['boneReciprocalActualPose']=a
 if q:r['shapeOwnersPassed']=q['ownerFloat32Exact']and q['virtualOwnerFloat32Exact'] and q['edgeViolations']==0 and q['areaViolations']==0
 if p:r['exactParentContacts']={k:p[k]for k in ['priorExternal','candidateExternal','added','removed','unresolved']}
 if m:
  x=m.get('totals') or {k:sum(v[k]for v in m['rows'])for k in ['points','worsened','uncertain','newlyInside','beforeAdverse','afterAdverse']}
  r['muscleReciprocal']=x
 if b:
  x=b.get('totals')or {k:sum(v[k]for v in b['rows'])for k in ['points','worsened','uncertain','rawAdverse','lodAdverse']}
  r['boneReciprocal']=x
 r['missing']=missing
 r['finitePointComparativePass']=not missing and r.get('shapeOwnersPassed') and all(r['exactParentContacts'][k]==0 for k in ['added','removed','unresolved']) and all(r['muscleReciprocal'][k]==0 for k in ['worsened','uncertain','newlyInside']) and all(r['boneReciprocal'][k]==0 for k in ['worsened','uncertain'])
 rows.append(r);print(a,'missing',missing,'pass',r['finitePointComparativePass'],r.get('exactParentContacts'),r.get('muscleReciprocal'))
out=dict(scope=__doc__,rows=rows,allFiniteComparativePass=all(r['finitePointComparativePass']for r in rows),realDeviceVerified=False,releaseReady=False);(O/'lower-seam-interguard2-report0330.json').write_text(json.dumps(out,indent=2))
