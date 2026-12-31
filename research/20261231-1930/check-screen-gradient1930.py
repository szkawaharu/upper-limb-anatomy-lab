"""Reproduce screen loss and check its analytic gradient away from pixel knots."""
from pathlib import Path
import sys,numpy as np
s=Path('research/20261231-1930/deltpost-screen1930.py').read_text();s=s[:s.index('P0=pos(Y)')]
exec(compile(s,'screen-reference','exec'))
exec(compile(Path('research/20261231-1930/screen-contour-addon1930.py').read_text(),'screen-contour','exec'))
q,G=screen.metric(Y,True);cv,CG=coverage.metric(Y,True);G+=CG
print(q,cv)
rng=np.random.default_rng(1930);rows=[]
for i in range(5):
 d=rng.normal(size=Y.shape);d[fixed]=0;d/=np.linalg.norm(d);eps=1e-4
 a=screen.metric(Y+eps*d)['loss']+coverage.metric(Y+eps*d)['loss'];b=screen.metric(Y-eps*d)['loss']+coverage.metric(Y-eps*d)['loss'];fd=(a-b)/(2*eps);pred=float(np.sum(G*d));rel=abs(fd-pred)/max(1,abs(fd),abs(pred));rows.append(dict(fd=fd,predicted=pred,relativeError=rel));assert rel<.004
Path('../grid1930/screen-gradient1930.json').write_text(json.dumps(dict(initial=q,coverage=cv,checks=rows,allPassed=True),indent=2));print(rows)
