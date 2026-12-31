"""Find a numerical sufficient-reference candidate for positive pair projection for joined groups7+8
projection at actual 135°. This is merely necessary to a strongly
monotone ambient map with same pins; no feasibility/contact claim.
Bound reference entries to [-1,1] and verify all pairs independently."""
import importlib.util,numpy as np,json
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from pathlib import Path
sp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g);rig=g.rigs[135]
rows=[]
for mode in ['fixed','slide']:
 mask=(g.owners!=1)if mode=='slide'else np.ones(len(g.ids),bool);mask&=np.isin(g.grp[g.ids],[7,8]);I=g.ids[mask];po=g.owners[mask];a=g.X[I];b=a.copy()
 for k in [1,2]:b[po==k]=g.transform(a[po==k],k,rig)
 i,j=np.triu_indices(len(a),1);x=a[i]-a[j];y=b[i]-b[j];d=(x*x).sum(1);mask=d>1e-16;x=x[mask];y=y[mask];d=d[mask]
 # sym(R^T J) corresponding pin-pair projection dot(R x,y)/||x||²
 A=(y[:,:,None]*x[:,None,:]).reshape(-1,9)/d[:,None];R=Rotation.from_rotvec(Rotation.from_quat(rig['humerus']['q']).as_rotvec()*.45).as_matrix()
 selected=set();history=[]
 for k in range(50):
  vals=A@R.ravel();ii=np.argsort(vals,kind='stable')[:300];selected.update(ii.tolist())
  s=np.array(sorted(selected));M=np.c_[-A[s],np.ones(len(s))];ans=linprog(np.r_[np.zeros(9),-1.],A_ub=M,b_ub=np.zeros(len(s)),bounds=[(-1,1)]*9+[(None,None)],method='highs');assert ans.success
  R=ans.x[:9].reshape(3,3);z=A@R.ravel();gap=ans.x[-1]-z.min();history.append(dict(iteration=k,constraints=len(s),lpUpper=float(ans.x[-1]),actualMinimum=float(z.min()),gap=float(gap)))
  if gap<1e-8:break
 sv=np.linalg.svd(R,compute_uv=False);ts=np.linspace(0,1,201);det=np.array([np.linalg.det((1-t)*np.eye(3)+t*R)for t in ts]);r=dict(mode=mode,reference=R.tolist(),pairs=len(A),minProjection=float(z.min()),lpUpper=float(ans.x[-1]),singularValues=sv.tolist(),determinant=float(np.linalg.det(R)),sampledLinearReferenceMinDet=float(det.min()),history=history,releaseReady=False)
 print(mode,{k:v for k,v in r.items()if k!='history'},flush=True);rows.append(r)
Path('../grid0700/lat135-joined78-reference0700.json').write_text(json.dumps(dict(scope=__doc__,angle=135,rows=rows,releaseReady=False),indent=2))
