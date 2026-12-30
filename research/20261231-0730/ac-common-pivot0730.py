"""Separate anatomical pivot calibration feasibility: one candidate AC point
inside convex hull of source paired-surface midpoints, with original rotations
retained and exact SC/new AC/GH connectivity. Existing AC anchor is NOT
replaced; old marker disconnection and all-body contact are measured."""
import importlib.util
spec=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(spec);spec.loader.exec_module(z)
import numpy as np,json,time
from scipy.spatial.transform import Rotation as R
from scipy.spatial import ConvexHull
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
O=z.O;N=lambda x:np.linalg.norm(x,axis=-1);ds={k:z.part(k)for k in ['scapula','clavicle']};grid=json.loads((O/'rig-grid0730.json').read_text())['rows']
mid=np.concatenate([np.load(O/f'ac-patch-{k}.npz')['midpoint']for k in ds]);hull=ConvexHull(mid);hA=hull.equations[:,:3];hB=hull.equations[:,3];sets=[]
for k,l in [('scapula','clavicle'),('clavicle','scapula')]:
 X,F,E,_,_=ds[k];x=z.samples(X,F,E);x=x[N(x)<35];di=ds[l][-1];src=z.dist(di,x);m=src<12
 sdf=np.load(O/f'ac-sdf-{l}.npz');sets.append((k,l,x[m],src[m],di,sdf['sdf'],float(sdf['lo']),float(sdf['h'])))
def eval(row,p,exact=False,ids=None):
 r=z.rel(row['bones']);A=np.eye(3)-r.as_matrix();t=A@p;out=[]
 for j,(k,l,x,src,di,sdf,lo,h)in enumerate(sets):
  if ids is not None:x=x[ids[j]];src=src[ids[j]]
  xx=r.apply(x)+t if k=='scapula' else r.inv().apply(x-t)
  if exact:
   X=ds[l][0];lb=N(np.maximum(np.maximum(X.min(0)-xx,xx-X.max(0)),0));m=lb<.2;d=lb.copy();d[m]=z.dist(di,xx[m])
  else:
   d=map_coordinates(sdf,((xx-lo)/h).T,order=1,mode='constant',cval=10.,prefilter=False)
  # For high angles require clear source surfaces. For 0..29°, original
  # neutral contains overlap. Use source-relative signed slack, not clinical.
  target=np.full(len(x),.04)if row['angle']>=30 else np.minimum(src,0)
  out.append((d-target,d))
 return out
# initial sample set includes original actual elevated angles and mid-grid
# high directions; verify all 185 poses after fitting.
train=[r for r in grid if r['angle']>=30 and r['angle'] in [30,45,60,75,90,105,120,135,150,170,180]and r['plane']in [0,40,90]]
p=mid.mean(0);act=[]
for r in train:
 d=eval(r,p,False);act.append([np.argsort(q[0])[:16]for q in d])
def con(p,exact=False):return np.r_[-hA@p-hB,np.concatenate([q[0]for r,i in zip(train,act)for q in eval(r,p,exact,i)])]
# Grid half-mm SDF is a search surrogate only: exact source constraints drive
# final acceptance. Initial approximate optimum, then exact adaptive sets.
sol=minimize(lambda p:p@p,p,jac=lambda p:2*p,method='SLSQP',constraints=[{'type':'ineq','fun':con}],options={'maxiter':100,'ftol':1e-9});p=sol.x;print('approx',sol.success,p,np.min(con(p)),flush=True)
for it in range(12):
 sol=minimize(lambda p:p@p,p,jac=lambda p:2*p,method='SLSQP',constraints=[{'type':'ineq','fun':lambda p:con(p,True)}],options={'maxiter':100,'ftol':1e-9});p=sol.x
 m=1e9;changed=False;t=time.time()
 for j,r in enumerate(train):
  d=eval(r,p,True);m=min(m,*[q[0].min()for q in d])
  for k,q in enumerate(d):
   ix=np.argsort(q[0])[:16];ix=ix[q[0][ix]<1e-5];old=len(act[j][k]);act[j][k]=np.unique(np.r_[act[j][k],ix]);changed|=len(act[j][k])!=old
 print('exact iter',it,sol.success,p,round(float(m),6),round(float((-hA@p-hB).min()),6),time.time()-t,flush=True)
 if m>=-1e-5 and (-hA@p-hB).min()>=-1e-8 or not changed:break
rows=[]
for r in grid:
 d=eval(r,p,True);rr=z.rel(r['bones']);t=(np.eye(3)-rr.as_matrix())@p;C=R.from_quat(r['bones']['clavicle']['q']);world=C.apply(t)*z.S
 b=json.loads(json.dumps(r['bones']));b['scapula']['p']=(np.array(b['scapula']['p'])+world).tolist();b['humerus']['p']=(np.array(b['humerus']['p'])+world).tolist()
 rows.append({'angle':r['angle'],'plane':r['plane'],'minSignedSlack':[float(q[0].min())for q in d],'minDistance':[float(q[1].min())for q in d],'penetrationSamples':[int((q[1]<0).sum())for q in d],'oldAcMarkerDisconnectionMm':float(N(t)),'baseBones':r['bones'],'bones':b})
 if r['angle']%30==0:print('GRID',r['plane'],r['angle'],rows[-1]['minSignedSlack'],round(float(N(t)),3),flush=True)
 (O/'ac-common-pivot0730.json').write_text(json.dumps({'scope':__doc__,'pivotOffsetMm':p.tolist(),'pivotNormMm':float(N(p)),'patchHullMinSlackMm':float((-hA@p-hB).min()),'trainingMinSlack':float(m),'rows':rows,'releaseReady':False},separators=(',',':')))
