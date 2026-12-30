"""Source chart diagnostics: original mesh/weights/material/lane and
actual high-angle shape. Correlation and source seam evidence, not causation
or attachment changes."""
import numpy as np,json
from pathlib import Path
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0700/results');S=.00555
N=lambda v:np.linalg.norm(v,axis=-1);vis=json.load(open('work0530/results/visible-boundary0530.json'))
rows=[]
for k in ('v60DeltAnt','v60DeltMid','v60DeltPost'):
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));fields=np.stack([np.fromfile(R/f'{k}-{v}.bin','<f4') for v in ('weights','lane','material')],1).astype(float);fields[:,1]/=5
 v=fields[F];s0=X[F[:,1]]-X[F[:,0]];s1=X[F[:,2]]-X[F[:,0]];e=N(s0);f=N(s1);h=np.sum(s0*s1,1);det=e*e*f*f-h*h;assert np.all(det>0)
 # Tangent gradient norm of each source scalar (per mm), using exact triangle coordinates.
 d0=v[:,1]-v[:,0];d1=v[:,2]-v[:,0]
 b0=(d0*f[:,None]**2-d1*h[:,None])/det[:,None];b1=(d1*e[:,None]**2-d0*h[:,None])/det[:,None]
 grad=b0[:,:,None]*s0[:,None,:]+b1[:,:,None]*s1[:,None,:];gn=N(grad);condition=(e*e+f*f)/A
 q=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3).astype(float)/S;ar=N(np.cross(q[F[:,1]]-q[F[:,0]],q[F[:,2]]-q[F[:,0]]))/A;bad=(ar<.5)|(ar>2)
 visible=np.unique([i for r in vis['rows']for m in r['muscles']if m['muscle']==k for i in m['visibleBadFaceIDs']]).astype(int);target=np.zeros(len(F),bool);target[visible]=True;mask=bad&target
 knots=(np.floor(v[:,:,1]*5).min(1)!=np.floor(v[:,:,1]*5).max(1));diff=fields[:,2]-fields[:,0]
 def stats(z):
  if not z.any():return {}
  return {'count':int(z.sum()),'sourceAreaQuantileMm2':np.percentile(A[z]/2,[0,10,50,90,100]).tolist(),'triangleConditionQuantile':np.percentile(condition[z],[0,10,50,90,100]).tolist(),'chartGradientQuantile':{n:np.percentile(gn[z,i],[0,10,50,90,95,99,100]).tolist()for i,n in enumerate(['weight','laneNormalized','material'])},'laneKnotFaces':int((knots&z).sum()),'laneKnotFraction':float(knots[z].mean()),'maxMaterialWeightDelta':float(np.abs(diff[np.unique(F[z])]).max(initial=0))}
 row={'muscle':k,'all':stats(np.ones(len(F),bool)),'bad':stats(bad),'visibleBad':stats(mask),'good':stats(~bad),'badSourceCount':int(bad.sum()),'badSourceKnotCount':int((bad&knots).sum()),'visibleBadSourceIDs':np.flatnonzero(mask).tolist()}
 print(k,'bad',row['badSourceCount'],'visible',row['visibleBad']['count'],'sourcearea bad/good',row['bad']['sourceAreaQuantileMm2'][2],row['good']['sourceAreaQuantileMm2'][2],'knot fraction bad/good',row['bad']['laneKnotFraction'],row['good']['laneKnotFraction'],'gradmed bad/good',[(z,round(row['bad']['chartGradientQuantile'][z][2],4),round(row['good']['chartGradientQuantile'][z][2],4))for z in row['bad']['chartGradientQuantile']],flush=True);rows.append(row)
(O/'source-chart-audit0700.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
