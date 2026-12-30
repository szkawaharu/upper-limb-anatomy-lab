"""Parameter diagnostic with byte-exact stock and exact pins. Balanced
diagonal product is not deformation-field determinant or tissue volume."""
from pathlib import Path
import numpy as np,json,hashlib,sys
mode=sys.argv[1];R=Path(f'/tmp/deltoid-{mode}0630');O=Path('work0630/results');S=.00555
N=lambda a:np.linalg.norm(a,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
vis=json.load(open('work0530/results/visible-boundary0530.json'))
keys=['v60DeltAnt','v60DeltMid','v60DeltPost'];stages=(['stock','bal25','bal50','bal75','bal100','bal50wide','bal25wide','bal50material','bal50wideMat','bal25wideMat','bal75wide']if mode=='balanced' else ['stock','ctrl25','ctrl50','ctrl100','ctrl25bal','ctrl50bal','ctrl100bal','ctrl50balWide','ctrl100balWide','ctrl50balBase','ctrl100balBase']);angles=[0,30,60,90,135,171];out=[]
for k in keys:
 vs=np.unique([i for r in vis['rows']for q in r['muscles']if q['muscle']==k for i in q['visibleBadFaceIDs']]).astype(int);boundary=np.unique([i for r in vis['rows']for q in r['muscles']if q['muscle']==k for i in q['boundaryFaceIDs']]).astype(int)
 X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);W=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');P=(W==0)|(W==1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
 def calc(v):
  er=N(v[E[:,1]]-v[E[:,0]])/L;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A
  return er,ar
 for a in angles:
  Q=np.fromfile(R/f'{k}-{a}-stock.f32','<f4').reshape(-1,3);q=Q.astype(float)/S;e0,a0=calc(q);bad0=(a0<.5)|(a0>2);visible=np.intersect1d(vs,np.flatnonzero(bad0));stageRows=[]
  for stage in stages:
   V=np.fromfile(R/f'{k}-{a}-{stage}.f32','<f4').reshape(-1,3);v=V.astype(float)/S;er,ar=calc(v);be=(er<.5)|(er>2);ba=(ar<.5)|(ar>2);diff=N(v-q)
   assert np.array_equal(V[P],Q[P]);stageRows.append({'stage':stage,'edgeBad':int(be.sum()),'areaBad':int(ba.sum()),'visibleBad':int(ba[vs].sum()),'boundaryBad':int(ba[boundary].sum()),'visibleStockBadCleared':int((~ba[visible]).sum()),'newAreaBad':int((ba&~bad0).sum()),'clearedAreaBad':int((~ba&bad0).sum()),'areaRange':[float(ar.min()),float(ar.max())],'edgeRange':[float(er.min()),float(er.max())],'meanMoveMm':float(diff.mean()),'maxMoveMm':float(diff.max()),'sha':H(V.tobytes()),'exactOwnerPins':int(P.sum())})
  row={'muscle':k,'angle':a,'stageRows':stageRows};out.append(row)
  if a>0:print(k,a,[(v['stage'],v['edgeBad']+v['areaBad'],v['visibleBad'],round(v['maxMoveMm'],2))for v in stageRows],flush=True)
(O/f'deltoid-{mode}-audit0630.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
