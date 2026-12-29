"""Diagnose which exact old body contacts can move under present proxy masks.
Actual source rest stock geometry is separate from matched posed DQS baseline; old procedural tendons
have no inferred fixed masks. No source pin or shape changes.
"""
from pathlib import Path as P
import numpy as np,json,hashlib
R=P('research');s=(R/'bone_independent0930.py').read_text();exec(compile(s[:s.index('out={};globaloff=')],'exact source and actual body inputs','exec'))
out=P('test-results/v077-neighbor-pin-0930');out.mkdir(parents=True,exist_ok=True)
def stock(k):
 a=next(x for x in qa['rows']if x['id']==k)
 bb=(S/a['rest']['file']).read_bytes();assert H(bb)==a['rest']['sha'];R0=np.frombuffer(bb,'<f4').reshape(-1,3).astype(float)/s
 wt=(S/a['weights']['file']).read_bytes();assert H(wt)==a['weights']['sha'];w=np.frombuffer(wt,'<f4');assert len(w)==len(R0)
 return R0,(w==0)|(w==1),w==0,w==1
rows=[]
targets=[('posteriorDeltoid','v60DeltMid'),('posteriorDeltoid','v59TrapLower'),('posteriorDeltoid','v59TrapMiddle'),('teresMinor','tendonT2'),('infraspinatus','tendonSupraspinatus')]
for name,k in targets:
 d=data[name];V,F,old,C,pin=[d[x]for x in ['V','F','DQS','C','pin']];B,G=actual[k];isstock=k.startswith('v')
 base,ub,_=pair(old,F,B,G);hit,uh,_=pair(C,F,B,G);new=hit-base
 rr={'muscle':name,'neighbor':k,'DQS':len(base),'candidate':len(hit),'newVersusDQS':len(new),'newUnresolved':len(uh-ub),'wholeTargetPins':int(pin.sum())}
 def counts(HH,otherPin=None):
  ij=np.asarray(sorted(HH),int).reshape(-1,2);p1=pin[F[ij[:,0]]].sum(1);res={'pairs':len(ij),'targetByFixedVertices':np.bincount(p1,minlength=4).tolist(),'targetFullyFixedFaces':int(np.unique(ij[p1==3,0]).size)}
  if otherPin is not None:
   p2=otherPin[G[ij[:,1]]].sum(1);res.update({'neighborByFixedVertices':np.bincount(p2,minlength=4).tolist(),'fullyFixedBoth':int(((p1==3)&(p2==3)).sum()),'targetAllFixedNeighborFree':int(((p1==3)&(p2<3)).sum()),'neighborAllFixedTargetFree':int(((p2==3)&(p1<3)).sum()),'bothAllFree':int(((p1==0)&(p2==0)).sum())})
  return res
 if isstock:
  B0,p2,o2,i2=stock(k);rr['neighborFixed']=int(p2.sum());rr['neighborOriginProxy']=int(o2.sum());rr['neighborInsertionProxy']=int(i2.sum())
  native,un,_=pair(V,F,B0,G);rr['sourceRestPairs']=len(native);rr['sourceRestUnresolved']=len(un);rr['newVersusSourceRest']=len(hit-native);rr['candidateVersusRestMasks']=counts(hit-native,p2);rr['newVersusDqsMasks']=counts(new,p2);rr['restMasks']=counts(native,p2)
 else:rr['newVersusDqsMasks']=counts(new)
 rows.append(rr);print('NEIGHBOR_PIN',json.dumps(rr),flush=True)
report={'scope':'Exact bone-aware candidate against actual stock/procedural posed body, distinguish source-rest vs DQS baseline and old proxy-mask feasibility; no clinical validation','rows':rows,'releaseReady':False};(out/'receipt.json').write_text(json.dumps(report,indent=2))
