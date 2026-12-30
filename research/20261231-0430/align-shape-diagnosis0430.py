"""Locate source rational sliver/curvature vs Float32 effects in the 11
contact-aligned shape failures. F64 smooth map and actual F32 compared;
no quality relaxation."""
from pathlib import Path
import numpy as np,json,importlib.util
from fractions import Fraction
D=Path('work0430/results');sp=importlib.util.spec_from_file_location('common',Path('work0430/common-map0430.py'));cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm);N=lambda a:np.linalg.norm(a,axis=-1);S=.00555
rows=[];r=json.load(open(D/'contactalign-geometry0430.json'))
for q in r['rows']:
 if not q['areaBad']:continue
 k=q['muscle'];P=D/f'{k}-contactalign';X=np.fromfile(str(P)+'-rest.f64','<f8').reshape(-1,3);Y=np.fromfile(str(P)+'-posed.f32','<f4').reshape(-1,3).astype(float);F=np.fromfile(str(P)+'-faces.u32','<u4').reshape(-1,3);par=np.fromfile(str(P)+'-parents.u32','<u4');oc=np.fromfile(str(P)+'-oldchild.u32','<u4');idx=np.array(q['badAreaChildIDs'],int);T=X[F[idx]];U=Y[F[idx]];W=cm.cmap(T.reshape(-1,3),48).reshape(T.shape);ar=lambda t:N(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]));l=np.maximum.reduce([N(T[:,1]-T[:,0]),N(T[:,2]-T[:,0]),N(T[:,2]-T[:,1])]);height=ar(T)/l/S;r0=ar(U)/ar(T);r1=ar(W)/ar(T)
 for i,fid in enumerate(idx):
  row={'muscle':k,'child':int(fid),'oldChild':int(oc[fid]),'originalParent':int(par[fid]),'actualAreaRatio':float(r0[i]),'F64ContinuousAreaRatio':float(r1[i]),'sourceAltitudeMm':float(height[i]),'sourceMaxEdgeMm':float(l[i]/S),'maxFloatVsContinuousMm':float(N(U[i]-W[i]).max()/S)};rows.append(row);print(row,flush=True)
(D/'align-shape-diagnosis0430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
