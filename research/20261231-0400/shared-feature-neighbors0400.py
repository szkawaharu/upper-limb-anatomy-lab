"""Exact shared-feature source-relative audit for five original atlas
neighbor meshes. Source nonmanifold and preexisting shared witnesses
reported, not asserted clean. Float32 candidate exact integer tests."""
from pathlib import Path
import sys,json,hashlib,importlib.util
import numpy as np
D=Path('work0330');R=Path('/tmp/stock-trap0330');O=Path('work0400/results');src=D/'repo/research/20261230-1100/exact-shared-feature1100.py';sp=importlib.util.spec_from_file_location('shared',src);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];tag='shared-fit-0.5-local0.8-local2.5';rows=[]
for k in keys:
 F=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3);V=np.fromfile(O/f'{k}-{tag}-30.f32','<f4').reshape(-1,3);Q=np.fromfile(R/f'{k}-30.f32','<f4').reshape(-1,3);p=m.pair_list(F);a=m.audit(X,F,p);b=m.audit(Q,F,p);c=m.audit(V,F,p);key=lambda z:{(tuple(x['pair']),x['kind'])for x in z['witnesses']};aa=key(a);bb=key(b);cc=key(c);r={'muscle':k,'source':len(aa),'stock':len(bb),'candidate':len(cc),'stockNewFromSource':len(bb-aa),'candidateNewFromSource':len(cc-aa),'newCandidateVsStock':len(cc-bb),'candidateRemovedVsStock':len(bb-cc),'sourceWitness':a['witnesses'],'stockNewWitness':[{'pair':list(x[0]),'kind':x[1]}for x in sorted(bb-aa)],'candidateNewWitness':[{'pair':list(x[0]),'kind':x[1]}for x in sorted(cc-aa)]};rows.append(r);print({j:v for j,v in r.items()if not j.endswith('Witness')},flush=True)
(O/'shared-feature-neighbors0400.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'rows':rows,'releaseReady':False},indent=2))
