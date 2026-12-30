"""Attribute 135-degree short source-ray first hits to their documented
source anchor blend, using same original source vertex weights and actual
rig. A bone-local coverage target is only a diagnostic: no source
attachment or physical coverage changes justified by a ray alone."""
from pathlib import Path
import numpy as np,json
from scipy.spatial.transform import Rotation
D=Path('work0430/results');R=Path('/tmp/stock-trap-high0330/reference');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);j=json.load(open(D/'high-source-ray0430.json'));rig=json.load(open('work0400/actual-shared/receipt.json'))['frames'][7]['bones'];anchors={'v59TrapMiddle':('trunk','scapula'),'v59TrapLower':('trunk','scapula'),'v59Lat':('trunk','humerus'),'v58Subscap':('scapula','humerus'),'v60DeltAnt':('clavicle','humerus'),'v60DeltPost':('scapula','humerus'),'v60PecAbd':('trunk','humerus')}
def tx(p,k):
 if k=='trunk':return p
 b=rig[k];return Rotation.from_quat(b['q']).apply(p-np.array(b['rest'])/S)+np.array(b['p'])/S
rows=[];witness=[]
for k,(a,b)in anchors.items():
 x=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4').astype(float);p=(1-w[:,None])*tx(x,a)+w[:,None]*tx(x,b)
 for bone in ('scapula','humerus','clavicle'):
  z=[q for q in j['witnesses']if q['yaw']==315 and q['bone']==bone and q['firstMuscle']==k and q['sourceFirstMm']<=20]
  if not z:continue
  out=[]
  for q in z:
   f0=f[q['sourceFace']];v=np.array(q['sourceBary']);cur=np.array(q['currentPointMm']);ref=(p[f0]*v[:,None]).sum(0);s=(x[f0]*v[:,None]).sum(0);rw=float(np.dot(w[f0],v));o={'bone':bone,'muscle':k,'pixel':q['pixel'],'sourceAnchorWeights':w[f0].tolist(),'interpolatedWeightTowardB':rw,'distanceToStockWeightedAnchorBaseMm':float(N(cur-ref)),'distanceToAAnchorRigidMm':float(N(cur-tx(s,a))),'distanceToBAnchorRigidMm':float(N(cur-tx(s,b))),'distanceToVisibleBoneRigidMm':q['targetDisplacementMm'],'sourceRayDistanceMm':q['sourceFirstMm']};out.append(o);witness.append(o)
  qt=lambda field:np.quantile([q[field]for q in out],[0,.1,.5,.9,1]).tolist();row={'bone':bone,'muscle':k,'anchorA':a,'anchorB':b,'count':len(out),'weightTowardB':qt('interpolatedWeightTowardB'),'distanceToStockBaseMm':qt('distanceToStockWeightedAnchorBaseMm'),'distanceToAAnchorRigidMm':qt('distanceToAAnchorRigidMm'),'distanceToBAnchorRigidMm':qt('distanceToBAnchorRigidMm'),'distanceToVisibleBoneTargetMm':qt('distanceToVisibleBoneRigidMm'),'sourceAllCornerWeightBAtLeastPoint95':sum(min(q['sourceAnchorWeights'])>=.95 for q in out),'sourceAllCornerWeightBAtMostPoint05':sum(max(q['sourceAnchorWeights'])<=.05 for q in out)};rows.append(row);print(row,flush=True)
(D/'high-anchor-ray0430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'witnesses':witness,'releaseReady':False},indent=2))
