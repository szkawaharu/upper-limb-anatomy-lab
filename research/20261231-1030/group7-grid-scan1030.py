"""Source-bound group7 chart basis scan at actual 90 degrees. Mandatory node
ratios are a necessary condition only for pairs in same material-connected
region (not a clinical or global infeasibility claim). No original pin
changes. Compare fixed and guarded release basis separately."""
from pathlib import Path
import importlib.util,json,itertools,numpy as np
P=Path('research/20261231-1000')
s=importlib.util.spec_from_file_location('pin',P/'component-grid-pin1000.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
rows=[]
for mode in ['fixed','slide']:
 for h in [8.,12.,16.,20.,24.]:
  for phase in itertools.product([0,1],repeat=3):
   q=m.constraint(7,mode,h,phase,90)[-1];rows.append({'mode':mode,'stepMm':h,'phase':list(phase),**q})
  print(mode,h,'best node ratio',min(x['mandatoryMaxRatio']for x in rows if x['mode']==mode and x['stepMm']==h),flush=True)
out={'scope':__doc__,'rows':rows,'releaseReady':False};Path('research/20261231-1030/group7-grid-scan1030.json').write_text(json.dumps(out,indent=2))
for m0 in ['fixed','slide']:
 q=[x for x in rows if x['mode']==m0 and x['targetResidualMm']<5e-8];print(m0,sorted(q,key=lambda x:(x['mandatoryMaxRatio'],x['nodes']))[:5])
