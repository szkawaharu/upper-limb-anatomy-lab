"""Trace exact source pectoralis material transport at reported visible loss.
Compare original field with unmodified weight rigid interpolation; no clinical attachment assumptions."""
from pathlib import Path as P
import json,hashlib,numpy as np,collections
from scipy.spatial.transform import Rotation
D=P('/tmp/gap1030');D=next(f.parent for f in D.rglob('receipt.json'));Q=P('/tmp/ray1030');Q=next(f.parent for f in Q.rglob('rays.json'))
O=P('test-results/v077-gap-material-field-1030');O.mkdir(parents=True,exist_ok=True)
r=json.load(open(D/'receipt.json'));ray=json.load(open(Q/'rays.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');s=.00555
def H(b):return hashlib.sha256(b).hexdigest()
def read(d,dt):b=(D/d['path']).read_bytes();assert H(b)==d['sha'];return np.frombuffer(b,dt).copy()
def qmul(a,b):
 a=np.asarray(a);b=np.asarray(b);v=np.cross(a[...,:3],b[...,:3])+a[...,:3]*b[...,3,None]+b[...,:3]*a[...,3,None];w=a[...,3]*b[...,3]-(a[...,:3]*b[...,:3]).sum(-1)
 return np.concatenate((v,w[...,None]),axis=-1)
def dq(a):
 q=np.array(a['q'],float);p=np.array(a['p'],float)/s-Rotation.from_quat(q).apply(np.array(a['rest'])/s)
 return q,.5*qmul(np.r_[p,0.],q)
def dqs(V,w,a,b):
 qa,da=dq(a);qb,db=dq(b)
 if qa@qb<0:qb=-qb;db=-db
 q=(1-w[:,None])*qa+w[:,None]*qb;d=(1-w[:,None])*da+w[:,None]*db;n=np.linalg.norm(q,axis=1);q/=n[:,None];d/=n[:,None];c=q.copy();c[:,:3]*=-1
 return Rotation.from_quat(q).apply(V)+2*qmul(d,c)[:,:3]
def rigid(V,a):return Rotation.from_quat(a['q']).apply(V-np.array(a['rest'])/s)+np.array(a['p'])/s
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
allrows=[]
for item in fr['pose']['targetRows']:
 id=item['id'];V=read(item['rest'],'<f4').reshape(-1,3).astype(float)/s;Y=read(item['positions'],'<f4').reshape(-1,3).astype(float)/s;F=read(item['faces'],'<u4').reshape(-1,3).astype(int);w=read(item['weights'],'<f4').astype(float)
 a=fr['prep']['bones']['clavicle']if id=='v60PecClav'else identity;b=fr['prep']['bones']['humerus']
 # None of these diagnostic alternatives contributes to a rendered production pose.
 X0=rigid(V,a);X1=rigid(V,b);L=(1-w[:,None])*X0+w[:,None]*X1;DQ=dqs(V,w,a,b)
 if id=='v59Lat':continue
 masks=[w==0,w==1];pin=masks[0]|masks[1];fixederr=[float(np.linalg.norm((L-Y)[m],axis=1).max())if m.any()else 0. for m in masks];dqpins=float(np.linalg.norm((DQ-Y)[pin],axis=1).max())if pin.any()else 0.
 rec={'muscle':id,'legacyFixed0':int(masks[0].sum()),'legacyFixed1':int(masks[1].sum()),'fixedLinearErrorsMm':fixederr,'fixedDQErrorMm':dqpins,'groups':[]}
 # Candidate fields preserve original stock pin coordinates exactly, not an inferred new origin.
 fields={'stock':Y,'linear':L,'dqs':DQ,'dqs-soft-origin2':dqs(V,w*w,a,b),'dqs-soft-origin3':dqs(V,w*w*w,a,b)}
 for k,x in fields.items():
  x[pin]=Y[pin]
 for mode in ('projectionLoss','hole','occluded'):
  z=[t for t in ray['samples']if t.get('muscle')==id and t['mode']==mode]
  if not z:continue
  ids=np.array([t['ids']for t in z]);bar=np.array([t['bary']for t in z]);P0=np.einsum('nvi,nv->ni',V[ids],bar);W=(w[ids]*bar).sum(1)
  vals={'n':len(z),'mode':mode,'weightQuantiles':np.quantile(W,[0,.1,.5,.9,1]).tolist(),'sourceWorldMmMedian':np.median(P0,axis=0).tolist(),'fixedAllFaces':int(pin[ids].all(1).sum()),'belowPoint2':int((W<.2).sum()),'abovePoint8':int((W>.8).sum()),'transport':{}}
  O0=np.einsum('nvi,nv->ni',X0[ids],bar)
  for k,x in fields.items():
   p=np.einsum('nvi,nv->ni',x[ids],bar);delta=np.linalg.norm(p-P0,axis=1);toOrigin=np.linalg.norm(p-O0,axis=1)
   vals['transport'][k]={'fromSourceMedianMm':float(np.median(delta)),'toOriginRigidMedianMm':float(np.median(toOrigin))}
  rec['groups'].append(vals);print('MATERIAL_TRANSPORT',id,json.dumps(vals),flush=True)
 # Evaluate raw boundary-only strain against exact original common source, not volume or bone certification.
 A=np.linalg.norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]),axis=1)
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);EL=np.linalg.norm(V[E[:,1]]-V[E[:,0]],axis=1)
 for k,x in fields.items():
  Ar=np.linalg.norm(np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]]),axis=1)/np.maximum(A,1e-20);Er=np.linalg.norm(x[E[:,1]]-x[E[:,0]],axis=1)/np.maximum(EL,1e-20)
  rec.setdefault('surface',{})[k]={'areaBandOut':int(((Ar<.5)|(Ar>2)).sum()),'edgeBandOut':int(((Er<.5)|(Er>2)).sum()),'maxMovementFromStockMm':float(np.linalg.norm(x-Y,axis=1).max()),'pinsExact':bool(np.array_equal(x[pin],Y[pin]))}
  # Exact common source f32 candidates used solely in an actual visual and separate geometry investigation.
  out=O/(id+'-'+k+'.f32');q=(x*s).astype('<f4');pin0=read(item['positions'],'<f4').reshape(-1,3);q[pin]=pin0[pin];out.write_bytes(q.tobytes());rec['surface'][k].update({'file':out.name,'sha256':H(out.read_bytes())})
 print('MATERIAL_SURFACE',id,json.dumps(rec['surface']),flush=True);allrows.append(rec)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'pose':fr['pose']['nominal'],'rows':allrows,'releaseReady':False},indent=2))
