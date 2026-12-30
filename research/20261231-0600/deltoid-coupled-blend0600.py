"""Same uniform blend of stock toward shared mid/post chart at five poses.
Exploratory tradeoff for observed excessive new posterior bulk. Exact
owners preserved; not an analytic volume map or release candidate."""
from pathlib import Path
import numpy as np,json
src=Path('work0600/deltoid-coupled0600.py').read_text();exec(compile(src[:src.index('base=[]')],'coupled-source','exec'))
out=[]
for f in (.2,.35,.5,.65):
 tag=f'coupled-blend-{f:g}';rows=[]
 for a in angles:
  y=np.concatenate([np.fromfile(O/f'{k0}-deltcoupled4-det-{a}.f32','<f4').reshape(-1,3)for k0 in keys]).astype(float)/S;v=stock[a].astype(float)/S;Y=v+f*(y-v);q=geometry(Y,a,None,tag);rows.append(q)
 out.append({'tag':tag,'factor':f,'rows':rows});print(tag,[(q['angle'],q['edgeBad']+q['areaBad'],q['visibleBadFaces'],round(q['maxDistanceToStockMm'],2))for q in rows],flush=True)
(O/'deltoid-coupled-blend0600.json').write_text(json.dumps({'scope':'Stock→shared chart blend of both muscles, exact owner but no material certificate.','rows':out,'releaseReady':False},indent=2))
