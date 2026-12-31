"""Necessary projected same-source point displacement bounds for newly
exposed serratus pixels under the 699 exact-rank-forced static proxy support nodes
and unchanged 2x material tetra singular bound. A failed bound rules out
that same-point stock target within this chart. It does not rule out other
free-source coverage or a different approved anatomical attachment model."""
from pathlib import Path
import json,numpy as np,importlib.util
D=Path('../grid1330');O=Path('../grid1300');s=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(s);s.loader.exec_module(g)
z=np.load(O/'serratus-canonical-chart-h12.npz');lo=z['lo'];n=z['n'];h=float(z['step']);node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;frozen=np.zeros(len(node),bool);rank=json.load(open(D/'static-row-rank1330.json'));assert rank['fullRankProved']and rank['staticRawCount']==56829;frozen[rank['exactSupportNodes']]=True;assert np.array_equal(node[frozen],z['field'][frozen]);q=json.load(open(D/'serratus-visible-source1330.json'));rows=[];witness=[]
for mode in ['fixed','slide']:
 rc=json.load(open(O/'ci-samebody'/mode/'receipt.json'))
 for view in ['lateral','oblique','default315']:
  a=[x for x in q['samples']if x['mode']==mode and x['view']==view and x['sourceDistanceMm']<=.5]
  if not a:continue
  X=np.array([x['nativePointMm']for x in a]);Y=np.array([x['stockPosePointMm']for x in a]);j,w=g.weights(X,lo,n,h);cam=next(e['r']['camera']for e in rc['frames']if e['view']==view);axis=np.array([np.sin(cam['yaw'])*np.cos(cam['pitch']),np.sin(cam['pitch']),np.cos(cam['yaw'])*np.cos(cam['pitch'])]);proj=np.eye(3)-np.outer(axis,axis);dx=np.linalg.norm((Y-X)@proj,axis=1)
  fixed=frozen[j];free=w*~fixed;cell=np.floor((X-lo)/h).astype(int);cell=np.minimum(cell,n-2);mat=z['retained'][tuple(cell.T)];assert mat.all()
  # For each static node anchor in same tetra, ||Y_k-X_k||<=3||X_k-X_anchor||
  # for all four nodes, since both original edge and mapped edge bounded
  # (the whole active tetra has singular max <=2). Linear interpolation
  # and fixed contribution gives a conservative displacement radius for X.
  loc=node[j];dist=np.linalg.norm(loc[:,:,None,:]-loc[:,None,:,:],axis=-1);r=3*np.einsum('nij,nj->ni',dist,free);r[~fixed]=np.inf;radius=r.min(1);known=np.isfinite(radius);margin=dx-radius;impossible=known&(margin>1.0);exactFrozen=known&(np.sum(free,axis=1)<1e-12)
  res={'mode':mode,'view':view,'matchedSourceSamples':len(a),'staticSupportedSameTet':int(known.sum()),'allNonzeroWeightsStatic':int(exactFrozen.sum()),'projectedTargetExceedsBoundWith1MmMargin':int(impossible.sum()),'medianFreeWeight':float(np.median(free.sum(1))),'medianBoundMm':float(np.median(radius[known]))if known.any()else None,'medianDesiredProjectedShiftMm':float(np.median(dx)),'maxStrictMarginMm':float(margin[known].max(initial=0))}
  rows.append(res);print(res,flush=True)
  for k in np.flatnonzero(impossible):witness.append({'mode':mode,'view':view,'pixel':a[k]['xy'],'nativeSourceMm':X[k].tolist(),'targetMm':Y[k].tolist(),'nodes':j[k].tolist(),'weights':w[k].tolist(),'static':fixed[k].tolist(),'desiredProjectedShiftMm':float(dx[k]),'maxDisplacementBoundMm':float(radius[k]),'marginMm':float(margin[k])})
(D/'visible-exact-support-bound1330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'witnesses':witness,'releaseReady':False},indent=2))
