"""Measure actual raw foreground boundary change in identical camera frames."""
from PIL import Image
import numpy as np,json
from pathlib import Path
D=Path('work0600/actual-delt');O=Path('work0600/results')
def fg(im):
 bg=im[30,700,:3].astype(int);return np.any(np.abs(im[:,:,:3].astype(int)-bg)>4,axis=2)
rows=[]
for i in (1,2,10,11,13):
 a=0 if i<3 else 9 if i<12 else 12;im=np.array(Image.open(D/f'trap-compare-{a}.png').convert('RGBA'));j=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));u=fg(im);v=fg(j);rm=u&~v;ad=v&~u
 ys=np.arange(75,300);xs=np.arange(290,520);X=np.broadcast_to(xs,(len(ys),len(xs)));p=np.where(u[75:300,290:520],X,-1).max(1);q=np.where(v[75:300,290:520],X,-1).max(1);m=(p>=0)&(q>=0);diff=p[m]-q[m]
 def box(m):
  y,x=np.where(m);return [int(x.min()),int(y.min()),int(x.max()),int(y.max())]if len(x)else None
 row={'frame':i,'baselineFrame':a,'removed':int(rm.sum()),'added':int(ad.sum()),'removedBBox':box(rm),'addedBBox':box(ad),'removedROI':int(rm[100:300,290:520].sum()),'addedROI':int(ad[100:300,290:520].sum()),'rightBoundaryRowsBoth':int(m.sum()),'rightBoundaryShrinkMaxPx':int(diff.max(initial=0)),'rightBoundaryGrowMaxPx':int(-diff.min(initial=0)),'rowsShrinkAbove2px':int((diff>2).sum()),'rowsGrowAbove2px':int((diff<-2).sum())};rows.append(row)
(O/'delt-visible-silhouette0600.json').write_text(json.dumps({'scope':'Raw RGBA foreground changes in same actual camera and body. Right-boundary window diagnostic, not anatomical correctness.','rows':rows,'releaseReady':False},indent=2))
