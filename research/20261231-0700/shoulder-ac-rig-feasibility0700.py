"""135-degree AC joint research-only minimum rotation screen. Scapular
AC pivot exactly fixed, clavicle unchanged. Does NOT adopt rig changes:
humeral glenoid anchor would need separate coupled correction and source
anatomical validation. No clinical angle/clearance claim."""
from pathlib import Path
import numpy as np,json,gzip,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
D=Path('work0330');O=Path('work0700/results');R=O/'shoulder-rig-bones';S=.00555;N=lambda x:np.linalg.norm(x,axis=-1)
rr=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(r['bones']for r in rr['stockFrames']if r['angle']==135 and r['yaw']==315)
parts={}
for k in ('scapula','clavicle','humerus'):
 X=np.fromfile(R/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.u32','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)
 b=vtk.vtkPolyData();p=vtk.vtkPoints();p.SetData(numpy_to_vtk(X,deep=True));b.SetPoints(p);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));b.SetPolys(cells);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b)
 q=rig[k];rot=Rotation.from_quat(q['q']);p0=np.array(q['p'])/S;r0=np.array(q['rest'])/S;parts[k]={'X':X,'F':F,'E':E,'samples':np.concatenate([X,X[E].mean(1),X[F].mean(1)]),'di':di,'poly':b,'bbox':[X.min(0),X.max(0)],'rot':rot,'p':p0,'r':r0}
def pose(k,X,delta=None):
 p=parts[k];r=p['rot']
 if k=='scapula'and delta is not None:r=delta*r
 return r.apply(X-p['r'])+p['p']
def inv(k,X,delta=None):
 p=parts[k];r=p['rot']
 if k=='scapula'and delta is not None:r=delta*r
 return r.inv().apply(X-p['p'])+p['r']
def dep(k,X):
 p=parts[k];lo,hi=p['bbox'];m=np.all((X>=lo)&(X<=hi),1);d=np.zeros(len(X));d[m]=np.maximum(-np.array([p['di'].EvaluateFunction(v)for v in X[m]]),0);return d
# Use source joint neighborhood around the exact modeled AC point.
ac=parts['scapula']['p'];sets=[]
for k,l in [('scapula','clavicle'),('clavicle','scapula')]:
 p=parts[k];x=p['samples'];posed=pose(k,x);sel=np.flatnonzero(N(posed-ac)<25)
 src=dep(l,x[sel]);base=dep(l,inv(l,posed[sel]));print(k,'near',len(sel),'baseline worse',int((base-src>.1).sum()),'max',float((base-src).max()),flush=True)
 # include worst 128 and representative 400 joint samples from same source.
 ex=base-src;worst=np.argsort(-ex)[:min(128,len(ex))];u=np.unique(np.r_[worst,np.arange(0,len(sel),max(1,len(sel)//400))]);sets.append((k,l,sel,x[sel],src,base,u))
def eval(d,full=False):
 rot=Rotation.from_rotvec(np.deg2rad(d));rows=[]
 for k,l,sel,x,src,base,u in sets:
  if not full:sel=sel[u];x=x[u];src=src[u];base=base[u]
  v=pose(k,x,rot);q=dep(l,inv(l,v,rot));ex=q-src;rows.append({'surface':k,'count':len(x),'newOver01':int((ex>.1).sum()),'maxExtra':float(ex.max(initial=0)),'rmsExcess':float(np.sqrt(np.mean(np.maximum(ex-.1,0)**2))),'maxDepth':float(q.max(initial=0))})
 return rows
def f(d):
 s=eval(d);return sum(x['rmsExcess']**2+.02*max(x['maxExtra']-.1,0)**2 for x in s)+.0008*np.dot(d,d)
base=eval(np.zeros(3),True);out=[]
for cap in (2.,5.):
 sol=minimize(f,np.zeros(3),method='Powell',bounds=[(-cap,cap)]*3,options={'maxiter':20,'maxfev':160,'xtol':.02,'ftol':1e-4});d=sol.x;rot=Rotation.from_rotvec(np.deg2rad(d));gh=np.array(rig['humerus']['p'])/S;gh2=ac+rot.apply(gh-ac)
 # AC pivot exactly unchanged; coupled glenoid/humerus anchor would shift.
 row={'componentBoundDeg':cap,'rotationDeg':d.tolist(),'rotationNormDeg':float(N(d)),'ACPivotShiftMm':0.,'GHPointShiftIfFollowingScapulaMm':float(N(gh2-gh)),'baseRows':base,'candidateRows':eval(d,True),'optimizerSuccess':bool(sol.success),'objective':float(sol.fun),'releaseReady':False};out.append(row);print(row,flush=True)
(O/'shoulder-ac-rig-feasibility0700.json').write_text(json.dumps({'scope':__doc__,'angle':135,'rows':out,'releaseReady':False},indent=2))
