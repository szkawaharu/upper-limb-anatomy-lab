"""Read-only H4/H2 exact source owner support sensitivity of final
free sample. No changed owner assignment, no new deformation adopted."""
from pathlib import Path
from fractions import Fraction as Q
import json,numpy as np
s=Path('research/20261231-1530/middle-owner-support-resolution1530.py').read_text()
# Reuse immutable source and sample construction, no bone distance rerun.
exec(compile(s[:s.index("atlas=json.load")],'last-witness-resolution','exec'))
idx=65075;rows=[]
for h in [4.,2.,1.]:
 lo=np.floor(W.min(0)/h)*h-h;hi=np.ceil(W.max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1
 owner=np.r_[W[raw],C[w==1].astype(float)/S0];j,v=weights(owner,lo,n,h);fix=np.unique(j[v>1e-12]);jj,ww=weights(Pts[idx:idx+1],lo,n,h);mask=np.isin(jj,fix)
 rows.append(dict(stepMm=h,supportIndices=jj[0].tolist(),weights=ww[0].tolist(),locked=mask[0].tolist(),freeWeightSum=float(ww[~mask].sum()),globalNodes=int(np.prod(n)),releaseReady=False))
print(rows)
(G/'last-witness-resolution1600.json').write_text(json.dumps(dict(scope=__doc__,sampleIndex=idx,sourcePointMm=Pts[idx].tolist(),rows=rows,releaseReady=False),indent=2))
