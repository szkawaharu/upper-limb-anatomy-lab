"""Source anchored middle deltoid: closest point on same actual relative
scapula/humerus screw or linear blend to stock positions, per pose and
one shared scalar. Pointwise numerical diagnostic only, not medical truth
or joint deformation feasibility."""
from pathlib import Path
import numpy as np,json,sys
src=Path('work0600/deltoid-chart0600.py').read_text();exec(compile(src[:src.index('base=[]')],'deltoid-source','exec'))
grid=np.linspace(0,1,101);lossS=np.zeros((len(X),len(grid)));lossL=lossS.copy();near=softB;rows=[]
for a in angles:
 s=stock[a].astype(float)/S;YA=poses[a][-2];YB=poses[a][-1];d=YB-YA;ls=[];ll=[]
 for t in grid:
  y,_=pose(np.full(len(X),t),a);ls.append(np.sum((y-s)**2,1));ll.append(np.sum((YA+t*d-s)**2,1))
 ls=np.array(ls).T;ll=np.array(ll).T;lossS+=ls;lossL+=ll
 for mode,L in [('screw',ls),('linear',ll)]:
  best=np.argmin(L,axis=1);dist=np.sqrt(L[np.arange(len(X)),best]);rw=grid[best];row={'angle':a,'mode':mode,'meanClosestMm':float(dist.mean()),'medianClosestMm':float(np.median(dist)),'nearBMedianClosestMm':float(np.median(dist[near])),'nearBMedianClosestWeight':float(np.median(rw[near])),'medianWeightDiffFromSource':float(np.median(np.abs(rw-w))),'nearBSourceWeightMedian':float(np.median(w[near]))};rows.append(row);print(row,flush=True)
targets={}
for mode,L in [('screw',lossS),('linear',lossL)]:
 best=np.argmin(L,axis=1);dist=np.sqrt(L[np.arange(len(X)),best]/len(angles));v=grid[best];v[pin]=w[pin];targets[mode]=v.tolist();print('shared',mode,'rms',dist.mean(),'nearB',np.median(dist[near]),'nearB t',np.median(v[near]),flush=True)
(O/'deltoid-orbit-fit0600.json').write_text(json.dumps({'scope':'Closest scalar to existing stock at actual five measured poses; pointwise diagnostic only.','rows':rows,'sharedTargets':targets,'releaseReady':False},separators=(',',':')))
