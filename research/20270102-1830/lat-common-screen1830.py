"""Numerical necessary screen for common LAT chart at measured 135, using
immutable original archived coordinates and distinct fixed/sliding pins.
Global upper chord and positive monotone projection are necessary only.
Determine whether current lattice's forced nodes contradict the material
bounds; never relax thresholds or claim anatomical infeasibility."""
from pathlib import Path
import importlib.util,numpy as np,json,itertools,os
from scipy.spatial.transform import Rotation
sp=importlib.util.spec_from_file_location('mat','research/20261231-1000/component-material1000.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);p=m.p;g=p.g;orig=g.grp.copy();g.grp=np.zeros_like(orig)
src=np.load('research/20261229-2330/native-lat-source2330.npz');assert np.array_equal(src['F'],g.F);g.X=src['X'].copy();assert np.array_equal((g.X*g.S).astype('<f4'),g.X0)
rig=g.rigs[135];rows=[];refs=[];out=Path('../grid1830/lat-common-screen1830.json')
for mode in ['fixed','slide']:
 sel=np.ones(len(g.ids),bool)if mode=='fixed'else g.owners!=1
 ix=g.ids[sel];own=g.owners[sel];X=g.X[ix];Y=X.copy()
 for k in [1,2]:Y[own==k]=g.transform(X[own==k],k,rig)
 i,j=np.triu_indices(len(X),1);A=X[i]-X[j];B=Y[i]-Y[j];d=np.sum(A*A,1);ok=d>1e-12;A,B,d=A[ok],B[ok],d[ok]
 best=None
 for f in np.linspace(.1,.9,81):
  R=Rotation.from_rotvec(Rotation.from_quat(rig['humerus']['q']).as_rotvec()*f).as_matrix();V=B@R;z=np.sum(A*V,1)/d
  v={'mode':mode,'fraction':float(f),'minProjection':float(z.min()),'nonpositivePairs':int((z<=0).sum()),'belowP005':int((z<.005).sum()),'matrix':R.tolist()}
  if best is None or v['minProjection']>best['minProjection']:best=v
 refs.append(best);print('reference',best,flush=True)
 for h,phase in [(12,(0,0,0)),(8,(0,0,1)),(8,(0,0,0)),(12,(0,1,1)),(16,(1,1,0)),(12,(1,0,1)),(6,(0,0,0)),(16,(0,0,0))]:
  lo,n,node,ii,pin,po,sp,V,dd,inf=p.constraint(0,mode,h,phase,135)
  uniq=np.sum(V*V,axis=0)>1-1e-10;A0=node[sp[uniq]];B0=(V.T@dd)[uniq]
  i,j=np.triu_indices(len(A0),1);A0=A0[i]-A0[j];B0=B0[i]-B0[j];s=np.sum(A0*A0,1)
  z=np.sum(A0*(B0@np.asarray(best['matrix'])),1)/s if len(s)else np.ones(1)
  # Upper bound over all mandatory nodes is sufficient to reject a
  # global material chart, if this lattice truly imposes that bound
  # everywhere; occupied-only chart not excluded by empty-domain pairs.
  row=dict(mode=mode,h=h,phase=phase,dims=n.tolist(),mandatoryMinProjected=float(z.min()),mandatoryNonpositive=int((z<=0).sum()),mandatoryBelowP005=int((z<.005).sum()),**inf);rows.append(row);print(row,flush=True)
  out.write_text(json.dumps(dict(scope=__doc__,referenceChoices=refs,rows=rows,releaseReady=False),indent=2)+'\n')
