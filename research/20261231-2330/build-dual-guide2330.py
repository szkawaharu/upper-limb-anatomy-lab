"""Combine a source-relative close-up crease objective and refreshed
actual-visible original source-ray guide with explicitly normalized group
weights. Both remain soft; true owner, bone/contact/shape gates hard.
No clinical requirement to hide exposed bone."""
from pathlib import Path
import json,numpy as np
G=Path('../grid2330');a=json.load(open(G/'close-crease-guide-central2330.json'));b=json.load(open(G/'refreshed-guide-safe2330.json'));assert a['candidate']==b['candidate']=='direct-combined-crease2300'
rows=[]
for group,rr,share in [('crease',a['rows'],.70),('ray',[q for q in b['rows']if q['safeAlpha']>.1],.30)]:
 if group=='crease':w=np.array([q['visibilityWeight']for q in rr],float)
 else:w=np.array([q['visibilityWeight']/(2+np.hypot(q['transverseMm'],min(q['alongMm'],0)))for q in rr],float)
 assert len(w)and (w>0).all()
 w*=share/w.sum()
 for q,v in zip(rr,w):x=dict(q);x['visibilityWeight']=float(v);x['guideGroup']=group;rows.append(x)
out=dict(scope=__doc__,kind='crease',candidate=a['candidate'],groupWeight={'crease':.70,'ray':.30},counts={'crease':len(a['rows']),'ray':len(rows)-len(a['rows'])},rows=rows,releaseReady=False)
(G/'dual-guide2330.json').write_text(json.dumps(out,indent=2));print(out['counts'],out['groupWeight'])
