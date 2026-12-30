"""Compare limited stock-to-motion-chart surface blends; original vertex
identities and exact owner bytes kept. A blend is not a volume-certified
map. Intended to identify real visible improvement with small distortion
from existing stock, before independent bone/contact and actual render."""
from pathlib import Path
import numpy as np,json,sys
from scipy.spatial import cKDTree
src=Path('work0600/deltoid-chart0600.py').read_text();exec(compile(src[:src.index('base=[]')],'deltoid-source','exec'))
r0=ratios(stock[135].astype(float)/S);target=visible[(r0[1][visible]<.5)|(r0[1][visible]>2)];seeds=np.unique(F[target]);dst=cKDTree(X[seeds]).query(X)[0];out=[]
for cand in ('deltchart3-det','deltstockchart3-det'):
 for radius in (0,12,22,35):
  if radius==0:infl=np.ones(len(X))
  else:
   t=np.clip(dst/radius,0,1);infl=1-t**3*(10-15*t+6*t*t)
  for a0 in (.1,.2,.3,.4,.5,.65,.8):
   tag=f'blend-{cand}-{radius}-{a0:g}';rows=[]
   for a in angles:
    p=stock[a].astype(float)/S;v=np.fromfile(O/f'{k}-{cand}-{a}.f32','<f4').reshape(-1,3).astype(float)/S;Y=p+a0*infl[:,None]*(v-p);q=geometry(Y,a,None,tag);rows.append(q)
   out.append({'tag':tag,'base':cand,'radiusMm':radius,'blend':a0,'rows':rows})
 print('DONE',cand,flush=True)
(O/'deltoid-blend0600.json').write_text(json.dumps({'scope':'Stock to source chart blends; original pin bytes preserved, no volume/contact proof.','rows':out,'releaseReady':False},indent=2))
for q in sorted(out,key=lambda q:(q['rows'][3]['visibleBadFaces'],q['rows'][3]['edgeBad']+q['rows'][3]['areaBad']))[:12]:
 d=q['rows'][3];print(q['tag'],d['visibleBadFaces'],d['edgeBad']+d['areaBad'],round(d['maxDistanceToStockMm'],2),round(d['meanDistanceToStockMm'],2))
