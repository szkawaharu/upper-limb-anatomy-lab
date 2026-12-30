"""Follow source ray to first muscle for oblique315 only (CPU matches actual
mask >.92). The first source hit is a soft visibility reference, not proof
of an attachment or a pose-specific coverage requirement."""
from pathlib import Path
import json,numpy as np,collections
D=Path('work0330');code=(D/'shoulder-source0330.py').read_text();exec(compile(code[:code.index('roi=(320,155,450,235)')],'same ray/projection source','exec'))
r=json.load(open(OUT/'shoulder-source0330.json'));rows=[];hitsOut=[]
for a in (30,60):
 frame=next(z for z in rr['frames']if z['angle']==a and z['yaw']==315 and z['mode']=='candidate');rg=frame['bones'];c=frame['camera'];pose=next(x for x in sr['poses']if x['angle']==a);poseV={p['id']:rd(R,pose['files'][p['id']],'<f4').astype(float)/S for p in sr['source']};poseV['v59TrapUpper']=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3).astype(float)/S
 weights={p['id']:np.fromfile(R/'reference'/f"{p['id']}-weights.bin",'<f4') for p in sr['source']}
 for boneid in ('clavicle','scapula','humerus'):
  ww=[x for x in r['witnesses']if x['angle']==a and x['yaw']==315 and x['bone']==boneid]
  if not ww:continue
  d=np.asarray(ww[0]['sourceDirection']);p0=np.array([x['sourceBonePointMm']for x in ww]);best=np.full(len(ww),np.inf);which=np.full(len(ww),'',dtype='<U32');face=np.full(len(ww),-1,int);bar=np.zeros((len(ww),3));allCur={}
  for name,(v,g)in src.items():
   ray=Rays(v,g,d)
   for ii,p in enumerate(p0):
    h=ray.trace(p)
    if h and h[0][0]<best[ii]:best[ii]=h[0][0];which[ii]=name;face[ii]=h[0][1];bar[ii]=h[0][2]
  for ii in np.flatnonzero(np.isfinite(best)):
   name=which[ii];v,g=src[name];f=g[face[ii]];b=bar[ii];sp=np.sum(v[f]*b[:,None],axis=0);y=np.sum(poseV[name][f]*b[:,None],axis=0);target=trans(sp,rg[boneid]);delta=target-y;z=basis(c)[2];axial=float(delta@z);transverse=np.linalg.norm(delta-axial*z)
   protect=C[f].tolist()if name=='v59TrapUpper'else ((weights[name][f]==0)|(weights[name][f]==1)).astype(int).tolist()
   w=ww[ii];o={**{k:w[k]for k in ('angle','yaw','pixel','bone','boneTriangle','pointMm','actualNewBeige')},'firstMuscle':name,'distanceMm':float(best[ii]),'face':int(face[ii]),'bary':b.tolist(),'sourcePointMm':sp.tolist(),'boneRigidSoftTargetMm':target.tolist(),'currentPointMm':y.tolist(),'deltaMm':delta.tolist(),'targetDistanceMm':float(np.linalg.norm(delta)),'transverseMm':float(transverse),'depthDeltaMm':axial,'sourceFixedClassesOrFlags':protect,'sourceWeights':(weights[name][f].tolist()if name!='v59TrapUpper'else None)}
   # Independently validate direct projected first hit for short first hits.
   if best[ii]<=20:
    if name not in allCur:allCur[name]=locator(v,g)
    poly,loc=allCur[name];t=vtk.reference(0.);sub=vtk.reference(0);cell=vtk.reference(0);qq=[0.,0.,0.];uv=[0.,0.,0.];ok=loc.IntersectWithLine((p0[ii]+d*1e-5).tolist(),(p0[ii]+d*60).tolist(),1e-9,t,qq,uv,sub,cell);qf=float(np.dot(np.asarray(qq)-p0[ii],d))if ok else None
    o['verifyFirstMm']=qf;o['firstDistanceErrorMm']=abs(qf-best[ii])if qf is not None else None
   hitsOut.append(o)
  s={'angle':a,'bone':boneid,'allRays':len(ww),'any60':int(np.isfinite(best).sum()),'distanceCounts':{str(k):int((best<=k).sum())for k in (1,2,3,5,10,20,40,60)},'firstByShortThreshold':{str(k):dict(collections.Counter(which[best<=k].tolist()))for k in (3,5,10,20)},'shortMuscleStats':{}}
  for name in sorted(set(which[best<=20])):
   h=[x for x in hitsOut if x['angle']==a and x['bone']==boneid and x['firstMuscle']==name and x['distanceMm']<=20]
   h0=[x for x in h if x['actualNewBeige'] and not any(x['sourceFixedClassesOrFlags'])]
   s['shortMuscleStats'][name]={'count':len(h),'actualBeigeAllFree':len(h0),'sourceFirstDistanceQuantiles':np.quantile([x['distanceMm']for x in h],[0,.25,.5,.75,1]).tolist(),'transverseQuantiles':np.quantile([x['transverseMm']for x in h],[0,.25,.5,.75,1]).tolist(),'targetDistanceQuantiles':np.quantile([x['targetDistanceMm']for x in h],[0,.25,.5,.75,1]).tolist(),'verifiedLabels':sum(x.get('verifyFirstMm')is not None for x in h),'maxVerifyErrorMm':max((x['firstDistanceErrorMm']for x in h if x.get('firstDistanceErrorMm')is not None),default=0.)}
  rows.append(s);print(s,flush=True)
(OUT/'other-source-targets0330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'witnesses':hitsOut,'releaseReady':False},indent=2))
