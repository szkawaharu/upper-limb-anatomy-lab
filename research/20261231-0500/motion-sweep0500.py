"""Apply explicit movement gate to earlier shared-map candidate at 30/60/90,
not just static shape and contact counts. Source-near scapula locations
are only model-support hypotheses; same original weights used as reference."""
from pathlib import Path
import json,gzip,numpy as np
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap0330');O=Path('work0500/results');P=Path('work0400/results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);mt=json.load(open(O/'high-motion-audit0500.json'));r=json.load(open(D/'payload/trap-compare-manifest.json'))['rig'];keys=list(mt['softSourceScapulaTargetIDs']);rows=[]
for a in (30,60,90):
 b=r[str(a)]['scapula'];rt=Rotation.from_quat(b['q']);tx=lambda x:rt.apply(x-np.array(b['rest'])/S)+np.array(b['p'])/S
 for k in keys:
  X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');A=tx(X);T=(1-w[:,None])*X+w[:,None]*A;ii=np.array(mt['softSourceScapulaTargetIDs'][k],int);expected=N(T-X)[ii];modes=[('stock',R/f'{k}-{a}.f32')]
  if a==30:
   modes.extend([('shared5',P/f'{k}-shared-fit-0.5-local0.8-local2.5-30.f32'),('scapGuard',P/f'{k}-scapcurl-guard-6-4-30.f32')])
  elif k!='v59TrapLower':modes.append(('shared4',P/f'{k}-shared-fit-0.5-{a}.f32'))
  for name,p in modes:
   if not p.exists():continue
   Y=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/S;mov=N(Y-X);rat=np.divide(mov[ii],expected,out=np.zeros_like(expected),where=expected>.01);row={'angle':a,'muscle':k,'mode':name,'sourceNearScapCount':len(ii),'nearMoving':int((mov[ii]>.01).sum()),'nearMovementMedianMm':float(np.median(mov[ii])),'weightedReferenceMedianMm':float(np.median(expected)),'medianMovementRatio':float(np.median(rat)),'wholeMovingVertices':int((mov>.01).sum()),'nearWeightedErrorMedianMm':float(np.median(N(Y[ii]-T[ii]))),'nearScapRigidErrorMedianMm':float(np.median(N(Y[ii]-A[ii])))};rows.append(row);print(row,flush=True)
(O/'motion-sweep0500.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
