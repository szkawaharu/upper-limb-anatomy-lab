"""Common smooth AC articular-normal research displacement fit from independent
five-plane geometry screens. Preserve source rotations and source points;
old point connection is not satisfied. Neutral source overlap unavoidable
for a continuous pose path; all nonzero sampled angles aim absolute margin."""
import json,numpy as np
from pathlib import Path
from scipy.interpolate import PchipInterpolator
O=Path('work0730/results')
p=[0,20,40,65,90]
N=[json.load(open(O/f'ac-minnormal-p{x}.json'))for x in p];L=[json.load(open(O/f'ac-minnormal-absolute-low-p{x}.json'))for x in p]
assert all(len(r)==37 for r in N)and all(len(r)==7 for r in L)
a=np.arange(0,181,5);v=np.max([[q['normalMinimumUpperBoundMm']for q in r]for r in N],axis=0);lo=np.max([[q['normalMinimumUpperBoundMm']for q in r]for r in L],axis=0);v[:7]=lo
# Keep a positive buffer above numerical search bracket; this is a stricter
# geometric candidate, not relaxing the .04mm optimization target.
v[1:]+=.05;v[0]=0.
# Same measured high relative plateaux, avoid tiny bisection-scale jumps.
v[a>=140]=max(v[a>=140])
spl=PchipInterpolator(a,v)
out={'scope':__doc__,'anglesDeg':a.tolist(),'normalMm':v.tolist(),'coefficients':spl.c.tolist(),'marginAboveSearchMm':.05,'sourceTrial':'fixed paired-source normal; separate translation only','releaseReady':False}
(O/'ac-spline-law0730.json').write_text(json.dumps(out,indent=2));print(list(zip(a,np.round(v,4))))
