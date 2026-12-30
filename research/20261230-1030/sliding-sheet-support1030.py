"""Assess whether the released latissimus sheet has remaining physical
bone ownership and geometric continuity to its other source components.
Close surface points are *not* new anatomical attachments."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1030/results');row=[]
for part in [0,7,8,9]:
 ids=pins[labs[pins]==part];own=owners[labs[pins]==part];row.append({'part':part,'vertices':int((labs==part).sum()),'ownerCounts':{int(k):int((own==k).sum())for k in np.unique(own)},'fixedAfterRelease':int((fix&(labs==part)).sum()),'seams':int((fix&(labs==part)&~np.isin(np.arange(len(fix)),pins)).sum())})
I=np.flatnonzero(labs==8);J=np.flatnonzero((labs!=8)&(np.arange(len(labs))<nlat));t=cKDTree(rest[J]);d,ix=t.query(rest[I]);idx=J[ix];other=labs[idx]
paths=[('fixed',None),('free','sliding-combined-first1000.npz'),('planar','sliding-combined-contact-3841030.npz'),('curved','sliding-combined-curved-3841030.npz'),('lift','sliding-lift-101030.npz')]
res=[]
for part in np.unique(other):
 sel=other==part
 if not sel.any():continue
 for r in [.25,.5,1,2,3,5,10]:
  a=sel&(d<=r)
  if not a.any():continue
  x=I[a];y=idx[a];restDist=N(rest[x]-rest[y]);r0={'otherPart':int(part),'distanceThresholdMm':r,'pairs':len(x),'sourceDistanceQuantiles':np.quantile(restDist,[0,.5,1]).tolist(),'poseRows':[]}
  for name,fn in paths:
   V=cur
   if fn:
    q=np.load(OUT/fn);rv=orig.copy();rv[q['index']]=q['position'];V=rv.astype(float)/S
   v=N(V[x]-V[y]);r0['poseRows'].append({'model':name,'distanceQuantilesMm':np.quantile(v,[0,.5,.95,1]).tolist(),'addedOver2Mm':int(((v-restDist)>2).sum()),'addedOver5Mm':int(((v-restDist)>5).sum())})
  res.append(r0)
(OUT/'sliding-sheet-support1030.json').write_text(json.dumps({'scope':__doc__,'ownerRows':row,'nearestRows':res,'releaseReady':False},indent=2))
for r in row:print(r,flush=True)
for r in res:
 if r['distanceThresholdMm']in [1,3,5]:print(r,flush=True)
# Preserve exact source nearest IDs for possible relative constraints with
# source shape, not a fabricated hard attachment.
np.savez_compressed(OUT/'sliding-sheet-nearest1030.npz',i=I,j=idx,d=d,other=other)
