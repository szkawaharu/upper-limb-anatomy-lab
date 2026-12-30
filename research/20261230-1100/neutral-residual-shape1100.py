"""Exact F32 bad face identities: diagnose remaining shape failures
without changing original source or attachment constraints."""
from pathlib import Path
import numpy as np,json,hashlib,sys
exec(Path('../../work1100/results/neutral-continuation1100.py').read_text().split('mode=sys.argv[1]')[0])
rows=[];fixed=set(map(int,pins));faceIDs=np.flatnonzero(active[F].all(1))
for name in sys.argv[1:]:
 v=np.fromfile(OUT/name,'<f4').reshape(-1,3);z=v[I].astype(float)/S;t=z[f];ed=N(t-t[:,[1,2,0]])/lengths;area=N(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]))/(ar*2);sv=np.linalg.svd(jgrad(z),compute_uv=False);bad=((ed<.5)|(ed>2)).any(1)|(area<.5)|(area>2)|(sv[:,0]>2)|(sv[:,1]<.5);rr=[]
 for k in np.flatnonzero(bad):
  ids=f0[k];row={'face':int(faceIDs[k]),'part':int(labels[ids[0]]),'vertices':ids.tolist(),'sourceEdgeMm':lengths[k].tolist(),'sourceAreaMm2':float(ar[k]),'edgeRatio':ed[k].tolist(),'areaRatio':float(area[k]),'singular':sv[k].tolist(),'trueOwnerPinCount':int(sum(int(i)in fixed for i in ids)),'sourcePositionMm':X[ids].tolist(),'candidatePositionMm':v[ids].astype(float).tolist()};rr.append(row);print(name,row,flush=True)
 rows.append({'file':name,'sha':H(v.tobytes()),'bad':rr})
(OUT/'neutral-residual-shape1100.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
