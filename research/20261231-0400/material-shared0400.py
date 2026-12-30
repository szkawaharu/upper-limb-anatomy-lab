"""Independent numerical Jacobian of the shared ambient four-muscle map
and its local curl repair. Nonmanifold source meshes: surface/near-surface
samples only, not certified tissue interior. Exact continuum analytic
velocity divergence-free; numerical integration and F32 checks separate."""
from pathlib import Path
import json,numpy as np
src=Path('work0400/refine-shared0400.py').read_text();exec(compile(src[:src.index('v0=base(X,24)')],'shared map','exec'))
rng=np.random.default_rng(401);P0=[];counts=[]
for k,x,f in zip(keys,xs,fs):
 i=rng.choice(len(x),160,replace=False);t=rng.choice(len(f),160,replace=False);p=x[f[t]].mean(1);nn=np.cross(x[f[t,1]]-x[f[t,0]],x[f[t,2]]-x[f[t,0]]);nn=nn/N(nn)[:,None];P0.extend([x[i],p+.1*nn,p-.1*nn]);counts.append({'muscle':k,'sourceVertices':160,'nearSurfaceSamples':320})
P0=np.concatenate(P0+[np.array(rec['centerMm'])]);x=full(P0,24);y=full(P0,48);back=full(y,48,True);jac=[];h=.001
for j in range(3):
 dz=np.zeros(3);dz[j]=h;jac.append((full(P0+dz,48)-full(P0-dz,48))/(2*h))
jac=np.stack(jac,axis=-1);det=np.linalg.det(jac);sv=np.linalg.svd(jac,compute_uv=False);out={'scope':__doc__,'counts':counts,'samples':len(P0),'interiorCertified':False,'RK24vs48MaxMm':float(N(y-x).max()),'return48MaxMm':float(N(back-P0).max()),'detRange':[float(det.min()),float(det.max())],'detMaxDeviation':float(np.abs(det-1).max()),'detOutside0.5to2':int(((det<.5)|(det>2)).sum()),'singularValueRange':[float(sv.min()),float(sv.max())],'releaseReady':False};(O/'material-shared0400.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
