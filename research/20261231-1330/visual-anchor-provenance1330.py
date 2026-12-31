"""Source proximity audit of static raw anchors in grid-independent
same-source visual target contradictions. Geometry provenance only;
a close surface is not histological attachment, far point may be
connected by fascia or other tissue. No owner assignment/change."""
from pathlib import Path
import numpy as np,json,hashlib
# Reuse source transform and exact pinned atlas identity checks.
s=Path('research/20261231-1300/serratus-provenance1300.py').read_text();s=s[s.index('from pathlib'):s.index('sc,sv=surface')];exec(compile(s,'source-provenance','exec'))
D0=Path('../grid1330');r=json.load(open(D0/'material-path-bound1330.json'));X=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3);static=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);ids=np.unique([w['staticRawIndex']for w in r['witnesses']]);assert static[ids].all();p=X[ids];out=[];dist={}
for k,fn in bones.items():
 di,v=surface(fn);dist[k]=np.abs(signed(di,p))
ribNames=[k for k in bones if k!='scapula'];rib=np.stack([dist[k]for k in ribNames]);j=rib.argmin(0);sc=dist['scapula'];ri=rib.min(0);lookup={int(x):i for i,x in enumerate(ids)}
for mode in ['fixed','slide']:
 for view in ['lateral','oblique']:
  w=[x for x in r['witnesses']if x['mode']==mode and x['view']==view];u=np.unique([x['staticRawIndex']for x in w]);i=np.array([lookup[int(k)]for k in u]);a=np.array([lookup[x['staticRawIndex']]for x in w]);
  row={'mode':mode,'view':view,'blockedTargets':len(w),'uniqueStaticRawAnchors':len(u),'uniqueWithin1MmScapula':int((sc[i]<=1).sum()),'uniqueWithin1MmRightRib':int((ri[i]<=1).sum()),'uniqueFarther5MmBoth':int(((sc[i]>5)&(ri[i]>5)).sum()),'targetCountsWithin1MmScapula':int((sc[a]<=1).sum()),'targetCountsWithin1MmRightRib':int((ri[a]<=1).sum()),'targetsFarther5MmBoth':int(((sc[a]>5)&(ri[a]>5)).sum()),'nearestScapulaMmQuantiles':np.quantile(sc[i],[0,.5,1]).tolist(),'nearestRibMmQuantiles':np.quantile(ri[i],[0,.5,1]).tolist()};print(row,flush=True);out.append(row)
rows=[{'staticRawIndex':int(k),'sourcePointMm':p[i].tolist(),'nearestScapulaMm':float(sc[i]),'nearestRightRibMm':float(ri[i]),'nearestRightRib':ribNames[j[i]]}for i,k in enumerate(ids)]
(D0/'visual-anchor-provenance1330.json').write_text(json.dumps({'scope':__doc__.strip(),'rows':out,'anchors':rows,'releaseReady':False},indent=2))
