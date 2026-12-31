"""Search separate material component lattice phases for stable numerical
owner row equations at measured135° without selecting or moving pins.
The all-determined-node pair ratio is a conservative priority heuristic,
not necessary for exterior omitted cells. No material/contact proof."""
import importlib.util,numpy as np,json,itertools,sys
from pathlib import Path
sp=importlib.util.spec_from_file_location('pin','research/20261231-1000/component-grid-pin1000.py');p=importlib.util.module_from_spec(sp);sp.loader.exec_module(p);g=p.g
rows=[]
for c in [0,7,8]:
 for m in ['fixed','slide']:
  if c==0 and m=='slide':continue
  for h in [16,12,10,8,6]:
   for ph in itertools.product([0,1],repeat=3):
    x=p.constraint(c,m,h,ph,135)[-1]
    rows.append(dict(group=c,mode=m,h=h,phase=ph,**x))
  z=[r for r in rows if r['group']==c and r['mode']==m and r['targetResidualMm']<5e-8 and r['mandatoryMinRatio']>=.5-1e-8 and r['mandatoryMaxRatio']<=2+1e-8]
  print(c,m,'qualifying',len(z),'best',sorted(z,key=lambda x:(x['nodes'],x['mandatoryMaxRatio']))[:3],flush=True)
Path('../grid0700/lat135-chart-phase0700.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
