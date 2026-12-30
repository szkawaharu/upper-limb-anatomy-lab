"""Retain the best motion-aware common source screw chart across all
measured pose samples (not last optimizer iteration). Evaluate hard owner
identity, source-near target movement, shape, and analytic sampled
determinants independently for 30/60/90/135. Research only."""
from pathlib import Path
import numpy as np,json,glob
O0=Path('work0500/results');src=Path('work0500/scap-common-chart0500.py').read_text();exec(compile(src[:src.index('fits=[];rows=[]')],'common source chart','exec'))
O=O0;records=[];candidates=[]
for p in O.glob('detchart*0500.json'):
 j=json.load(open(p));h=[q for q in j['history']if q['detBad']==0 and q['nearStationary']==0];h=sorted(h,key=lambda x:(x['shapeBad'],x['shapeLoss']))[:3]
 for q in h:candidates.append((j,q,p.name))
for p in O.glob('directchart*0500.json'):
 j=json.load(open(p))
 if j.get('complete'):candidates.append((j,j['best'],p.name))
for j,q,name in candidates:
 terms=np.array(j['terms']);A,G=evalmat(z,terms);c=np.array(q['params']);raw=A@c;t,fac=smoothclip(raw);grad=np.stack([g@c for g in G],axis=1)*fac[:,None];pinerr=float(np.abs(t[pin]-w[pin]).max(initial=0));floor=float(j['floor']);softvi=float(np.maximum(floor*w[soft]-t[soft],0).max(initial=0));rows=[]
 try:
  for a in (30,60,90,135):
   Y,det=mappts(t,grad,a,'screw');loss,rr=calc(Y,det,a);rows.append({'angle':a,'shapeLoss':loss,'shapeBad':sum(z['edgeBad']+z['areaBad']for z in rr),'detBad':sum(z['sampledDetOutsidePoint5to2']for z in rr),'nonPositive':sum(z['sampledNonPositiveDet']for z in rr),'nearStationary':sum(z['nearStationary']for z in rr),'rows':rr})
 except ValueError:continue
 # No motion freeze; source exact owner before exact-copy tolerance; soft source target floor.
 passMove=all(z['nearStationary']==0 and all(m['nearMoveMedianRatio']>=.5 for m in z['rows'])for z in rows);record={'source':name,'iteration':q.get('iteration','direct'),'degree':j['degree'],'floor':floor,'params':q['params'],'terms':j['terms'],'pinError':pinerr,'softFloorMaxViolation':softvi,'movementPass':passMove,'detSamplesPass':all(z['detBad']==0 and z['nonPositive']==0 for z in rows),'rows':rows,'sumShapeBad':sum(z['shapeBad']for z in rows),'highShapeBad':rows[-1]['shapeBad']};records.append(record);print(name,record['iteration'],[z['shapeBad']for z in rows],[z['detBad']for z in rows],'pin',pinerr,'floor',softvi,'move',passMove,flush=True)
assert records;best=min(records,key=lambda r:(not r['movementPass'],not r['detSamplesPass'],r['pinError']>1e-6,r['softFloorMaxViolation']>.01,r['highShapeBad'],r['sumShapeBad']))
terms=np.array(best['terms']);A,G=evalmat(z,terms);c=np.array(best['params']);raw=A@c;t,fac=smoothclip(raw);grad=np.stack([g@c for g in G],axis=1)*fac[:,None]
for a in (30,60,90,135):
 Y,det=mappts(t,grad,a,'screw');calc(Y,det,a,'chartbest')
out={'scope':__doc__,'sourceCenterMm':ctr.tolist(),'sourceScaleMm':scale.tolist(),'candidates':records,'selected':best,'releaseReady':False};(O/'chartbest0500.json').write_text(json.dumps(out,indent=2));print('SELECTED',best['source'],best['iteration'],best['highShapeBad'],best['sumShapeBad'],best['detSamplesPass'],best['movementPass'],flush=True)
