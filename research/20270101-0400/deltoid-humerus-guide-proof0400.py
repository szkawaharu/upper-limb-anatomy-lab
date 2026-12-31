"""Re-evaluate exactly mapped earlier visible source/pose humerus witnesses
for separate gap and clearance trials, not a raster or clinical claim."""
from pathlib import Path
import json,gzip,hashlib,numpy as np,importlib.util
D=Path('../grid1400');G=Path('../grid0400');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
w=[x for x in json.load(gzip.open('research/20270101-0130/source-relative-gap-witnesses0130.json.gz'))if x['bone']=='humerus'and x['sourceNearestMuscle']in ['v60DeltMid','v60DeltPost']]
tags=['direct-broad-normal0000','deltoid-humerus-gap-c0400','deltoid-humerus-clearance-a0400'];data={}
for t in tags:
 P=D/(t+'-parts');q=json.load(open(P/'receipt.json'));assert q['allShapeAndOwnersPassed']
 for r in q['rows']:
  k=r['id']
  def read(n,v,d):
   b=(P/f'{k}-{n}.bin').read_bytes();assert H(b)==r[d];return np.frombuffer(b,v).reshape(-1,3)
  X=read('decoded','<f8','decodedSHA')/S;F=read('faces','<u4','facesSHA');data[t,k]=(X,F)
rows=[]
for k in ['v60DeltMid','v60DeltPost']:
 W=[v for v in w if v['sourceNearestMuscle']==k];Y=np.asarray([v['bonePosedMm']for v in W]);B=np.asarray([v['posedMuscleBary']for v in W]);I=np.asarray([v['posedMuscleFace']for v in W]);ref=np.asarray([v['posedMuscleClosestMm']for v in W]);X,F=data[tags[0],k];p=np.einsum('ij,ijk->ik',B,X[F[I]]);assert np.max(abs(p-ref))<1e-8
 base=np.linalg.norm(Y-p,axis=1)
 for t in tags[1:]:
  X1,F1=data[t,k];assert np.array_equal(F,F1);p1=np.einsum('ij,ijk->ik',B,X1[F1[I]]);after=np.linalg.norm(Y-p1,axis=1);d=base-after;row=dict(muscle=k,candidate=t,points=len(W),improved=int((d>1e-6).sum()),worsened=int((d<-1e-6).sum()),medianBaseMm=float(np.median(base)),medianAfterMm=float(np.median(after)),meanReductionMm=float(d.mean()),maxImprovementMm=float(d.max(initial=0)),maxWorseMm=float((-d).max(initial=0)))
  rows.append(row);print(row)
q=dict(scope=__doc__,rows=rows,releaseReady=False);(G/'deltoid-humerus-guide-proof0400.json').write_text(json.dumps(q,indent=2))
