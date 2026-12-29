"""Verify original stock-neighbor support planes and smooth gradients on exact bone-aware candidate.
No coordinates or pins are changed."""
from pathlib import Path as P
import numpy as np,json,hashlib
from fixed_neighbor_support0930 import FixedSurfaceSupport
R=P('research');s0=(R/'bone_independent0930.py').read_text();exec(compile(s0[:s0.index('out={};globaloff=')],'exact source/actual body inputs','exec'))
out=P('test-results/v077-fixed-neighbor-support-0930');out.mkdir(parents=True,exist_ok=True)
d=data['posteriorDeltoid'];d={'name':'posteriorDeltoid',**d,'Y':d['DQS'],'vid':np.arange(len(d['V']))};p0=np.load(maproot/'posterior-full-source.npz');assert len(d['V'])==22025;t=np.load(postroot/'original-boundary-tets.npz');d['pin']=d['pin'].copy();d['pin'][t['surfaceOnlyIndices']]=True
X=d['C'];Y=d['DQS'];W=d['V'];rows=[]
for k in ['v60DeltMid','v59TrapLower','v59TrapMiddle']:
 a=next(x for x in qa['rows']if x['id']==k);b=(S/a['rest']['file']).read_bytes();assert H(b)==a['rest']['sha'];B0=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s;B1,G=actual[k]
 sup=FixedSurfaceSupport(d,B0,B1,G,k,enumerate_pairs,sat);old=sup.refresh(Y,1.,.30);new=sup.refresh(X,1.,.30)
 g=np.zeros_like(X);f=sup.energy_grad(X,g,400.);u=np.random.default_rng(714).normal(size=X.shape);u[d['pin']]=0;u/=np.linalg.norm(u);h=1e-5
 fd=(sup.energy_grad(X+h*u,np.zeros_like(X),400.)-sup.energy_grad(X-h*u,np.zeros_like(X),400.))/(2*h);ad=float((g*u).sum());assert abs(fd-ad)<1e-3*max(1.,abs(fd))
 r={'name':k,'priorDQS':old,'boneCandidate':new,'gradient':{'fd':fd,'analytic':ad,'absError':abs(fd-ad),'value':f}};rows.append(r);print('FIXED_SUPPORT',json.dumps(r),flush=True)
report={'scope':'One-sided exact stock source-rest-separated support planes and numerical gradient verification, no changes to source or candidate','rows':rows,'releaseReady':False};(out/'receipt.json').write_text(json.dumps(report,indent=2))
