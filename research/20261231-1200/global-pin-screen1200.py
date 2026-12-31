"""Research: screen a shared ambient chart at measured 90 degrees only.
No extension to 171 (known incompatible global upper Lipschitz bound).
A positive pin-pair monotonic projection is a necessary check, not
proof of a globally injective or material-feasible deformation."""
import importlib.util,numpy as np,json,itertools
from scipy.spatial.transform import Rotation
from pathlib import Path
sp=importlib.util.spec_from_file_location('mat','research/20261231-1000/component-material1000.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);p=m.p;g=p.g;orig=g.grp.copy();g.grp=np.zeros_like(orig)
rig=g.rigs[90];rows=[];refs=[]
for mode in ['fixed','slide']:
 sel=np.ones(len(g.ids),bool)if mode=='fixed'else g.owners!=1
 ix=g.ids[sel];own=g.owners[sel];X=g.X[ix];Y=X.copy()
 for k in [1,2]:Y[own==k]=g.transform(X[own==k],k,rig)
 i,j=np.triu_indices(len(X),1);A=X[i]-X[j];B=Y[i]-Y[j];d=np.sum(A*A,1);ok=d>1e-12;A,B,d=A[ok],B[ok],d[ok]
 best=None
 for f in np.linspace(.15,.6,19):
  R=Rotation.from_rotvec(Rotation.from_quat(rig['humerus']['q']).as_rotvec()*f).as_matrix();V=B@R;z=np.sum(A*V,1)/d
  v={'mode':mode,'fraction':float(f),'minProjection':float(z.min()),'nonpositivePairs':int((z<=0).sum()),'matrix':R.tolist()}
  if best is None or v['minProjection']>best['minProjection']:best=v
 refs.append(best);print(best,flush=True)
 for h in [16,12,8,6]:
  for phase in itertools.product([0,1],repeat=3):
   lo,n,node,ii,pin,po,sp,V,dd,inf=p.constraint(0,mode,h,phase,90)
   uniq=np.sum(V*V,axis=0)>1-1e-10;A0=node[sp[uniq]];B0=(V.T@dd)[uniq]
   i,j=np.triu_indices(len(A0),1);A0=A0[i]-A0[j];B0=B0[i]-B0[j];s=np.sum(A0*A0,1)
   z=np.sum(A0*(B0@np.asarray(best['matrix'])),1)/s if len(s)else np.ones(1)
   row=dict(mode=mode,h=h,phase=phase,dims=n.tolist(),mandatoryMinProjected=float(z.min()),mandatoryNonpositive=int((z<=0).sum()),**inf);rows.append(row)
   if inf['targetResidualMm']<5e-8 and row['mandatoryMinProjected']>0:print('feasible basis screen',row,flush=True)
Path('../grid1200/global-pin-screen1200.json').write_text(json.dumps({'scope':__doc__,'referenceChoices':refs,'rows':rows,'releaseReady':False},indent=2))
