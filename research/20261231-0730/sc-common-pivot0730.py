"""Separate research SC pivot calibration using one fixed point within source
clavicle/manubrium paired-surface hull. Original rotations preserved; old
SC marker offset tracked. No source muscle attachment change or adoption."""
import importlib.util
sp=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(sp);sp.loader.exec_module(z)
import numpy as np,json,vtk,time
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
from scipy.spatial.transform import Rotation as R
from scipy.spatial import ConvexHull
from scipy.optimize import minimize
O=z.O;N=lambda x:np.linalg.norm(x,axis=-1);P=O/'coupled-torso';sc=np.array(z.rows[0]['clavicle']['rest'])/z.S-z.ac
def part(k):
 if k=='clavicle':X,F,E,b,di=z.part(k)
 else:
  X=np.fromfile(P/f'{k}.f32','<f4').reshape(-1,3).astype(float)/z.S-z.ac;F=np.fromfile(P/f'{k}.u32','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)
  b=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(X,deep=True));b.SetPoints(pt);cells=vtk.vtkCellArray();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));b.SetPolys(cells);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b)
 return {'X':X,'samples':z.samples(X,F,E),'di':di,'lo':X.min(0),'hi':X.max(0)}
ds={k:part(k)for k in ['clavicle','manubrium','R1','R2']};mid=np.concatenate([np.load(O/f'sc-patch-{k}-{l}.npz')['midpoint']for k,l in [('clavicle','manubrium'),('manubrium','clavicle')]]);hull=ConvexHull(mid);hA=hull.equations[:,:3];hB=hull.equations[:,3]
sets=[]
def dist(l,x):
 b=ds[l];lb=N(np.maximum(np.maximum(b['lo']-x,x-b['hi']),0));m=lb<.25;out=lb.copy();out[m]=z.dist(b['di'],x[m]);return out
for l in ['manubrium','R1','R2']:
 for k,l in [('clavicle',l),(l,'clavicle')]:
  x=ds[k]['samples'];src=dist(l,x);sets.append((k,l,x,src))
grid=json.loads((O/'rig-grid0730.json').read_text())['rows']
def eval(r,p,ids=None):
 C=R.from_quat(r['bones']['clavicle']['q']);delta=(np.eye(3)-C.as_matrix())@p;out=[]
 for j,(k,l,x,src) in enumerate(sets):
  if ids is not None:x=x[ids[j]];src=src[ids[j]]
  xx=C.apply(x-sc)+sc+delta if k=='clavicle' else C.inv().apply(x-sc-delta)+sc
  d=dist(l,xx);target=np.full(len(x),.04) if r['angle']>=30 else np.minimum(src,0)
  out.append((d-target,d))
 return out
train=[r for r in grid if r['angle']in [5,10,20,30,45,60,90,120,135,170]and r['plane']in [0,40,90]]
p=mid.mean(0);act=[]
for r in train:
 d=eval(r,p);q=eval(r,np.zeros(3));act.append([np.unique(np.r_[np.argsort(x[0])[:12],np.argsort(y[0])[:12]])for x,y in zip(d,q)])
print('initial',p,'hull',(-hA@p-hB).min(),flush=True)
def con(p):return np.r_[-hA@p-hB,np.concatenate([q[0]for r,i in zip(train,act)for q in eval(r,p,i)])]
for it in range(10):
 sol=minimize(lambda p:p@p,p,jac=lambda p:2*p,method='SLSQP',constraints=[{'type':'ineq','fun':con}],options={'maxiter':150,'ftol':1e-9});p=sol.x;m=1e9;change=False;t=time.time()
 for j,r in enumerate(train):
  d=eval(r,p);m=min(m,*[q[0].min()for q in d])
  for k,q in enumerate(d):
   ix=np.argsort(q[0])[:16];ix=ix[q[0][ix]<1e-5];old=len(act[j][k]);act[j][k]=np.unique(np.r_[act[j][k],ix]);change|=old!=len(act[j][k])
 print('iter',it,sol.success,p,round(float(m),6),round(float((-hA@p-hB).min()),7),time.time()-t,flush=True)
 if m>=-1e-5 and (-hA@p-hB).min()>=-1e-8 or not change:break
rows=[]
for r in grid:
 q=eval(r,p);C=R.from_quat(r['bones']['clavicle']['q']);delta=(np.eye(3)-C.as_matrix())@p
 rows.append({'angle':r['angle'],'plane':r['plane'],'minSlack':[float(v[0].min())for v in q],'minDistances':[float(v[1].min())for v in q],'oldSCMarkerShiftMm':float(N(delta)),'translationWorld':(delta*z.S).tolist()})
 if r['angle']%30==0:print('GRID',r['plane'],r['angle'],rows[-1]['minSlack'],float(N(delta)),flush=True)
 (O/'sc-common-pivot0730.json').write_text(json.dumps({'scope':__doc__,'offsetMm':p.tolist(),'normMm':float(N(p)),'hullSlackMm':float((-hA@p-hB).min()),'trainingMinSlack':float(m),'pairs':[s[:2]for s in sets],'rows':rows,'releaseReady':False},separators=(',',':')))
