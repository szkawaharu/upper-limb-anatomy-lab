"""Identify same-view bone ID pixels and nearby muscle IDs persisting despite both
135-degree diagnostic replacements. Screen-space proximity only, not anatomical
coverage requirement or surface contact. Do not infer owner reassignment."""
import numpy as np,json,sys
from pathlib import Path
from scipy.ndimage import binary_dilation
from collections import defaultdict
D=Path('research/20270101-0900');C=Path(sys.argv[1]);arts=json.load(open(C/'artifacts.json'))
rows=[]
for art in arts:
 g=art['group'];p=C/g
 q=json.load(open(p/'receipt.json'));colors=q['legend'];assert q['complete']
 bones={k:v for k,v in colors.items() if k.startswith('bone:right:')and k.split(':')[-1] in ['humerus','scapula','clavicle']}
 muscles={k:v for k,v in colors.items() if k.startswith('muscle:right:')and k.split(':')[-1].startswith(('v58','v59','v60'))}
 for v in sorted(set(f['view']for f in q['frames'])):
  frames={}
  for state in ['stock','both']:
   f=next(x for x in q['frames']if x['view']==v and x['state']==state and x['pass']=='id');c=f['r']['capture'];frames[state]=np.fromfile(p/(v+'-'+state+'-id.rgba'),'u1').reshape(c['h'],c['w'],4)[:,:,:3]
  ids={state:{k:np.all(im==np.array(col),axis=-1)for k,col in {**bones,**muscles}.items()}for state,im in frames.items()}
  for bone in bones:
   s=ids['stock'][bone];b=ids['both'][bone];persist=s&b;near=[]
   for m in muscles:
    a=binary_dilation(ids['stock'][m],iterations=3)&s;c=binary_dilation(ids['both'][m],iterations=3)&b;w=a&c
    if a.any()or c.any():near.append({'muscle':m,'stockNear3px':int(a.sum()),'bothNear3px':int(c.sum()),'sameBoundaryPixels':int(w.sum())})
   rows.append({'group':g,'view':v,'bone':bone,'stockExactIDPixels':int(s.sum()),'bothExactIDPixels':int(b.sum()),'sameBonePixels':int(persist.sum()),'nearbyMuscles':sorted(near,key=lambda x:-x['sameBoundaryPixels'])})
q={'scope':__doc__,'rows':rows,'views':len({r['view']for r in rows}),'releaseReady':False}
(D/'persistent-visible-bone-border0900.json').write_text(json.dumps(q,indent=2))
for r in rows:
 print(r['view'],r['bone'].split(':')[-1],r['stockExactIDPixels'],r['bothExactIDPixels'],r['sameBonePixels'],[(x['muscle'].split(':')[-1],x['sameBoundaryPixels'])for x in r['nearbyMuscles'][:4]])
