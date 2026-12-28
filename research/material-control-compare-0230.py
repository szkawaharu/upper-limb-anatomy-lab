"""Independent shape/strain comparison of actual source material curve
transport alternatives (stock, LBS, fan and dual-quaternion curve controls).
Exact stage arrays checked against prior actual WebKit stock artifact.
No anatomical ownership change or release acceptance."""
from pathlib import Path as P
import numpy as np,json,hashlib,zlib,base64,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
W=P('test-results/v077-material-control-0230');A=P('test-results/v077-actual-stock-2330');R=P('research');AT=P('/tmp/upper-limb-atlas');s=.00555
J=lambda p:json.loads(p.read_text());H=lambda b:hashlib.sha256(b).hexdigest();N=lambda z:np.linalg.norm(z,axis=-1)
rec=J(W/'receipt.json');prior=J(A/'receipt.json');assert rec['complete'] and prior['complete']
m=J(R/'v077-20261229-0200-visual-op-manifest.json');raw=zlib.decompress(base64.b64decode(''.join((R/p).read_text()for p in m['parts'])));assert H(raw)==m['payloadSha256'];pack=json.loads(raw);q=next(f for f in pack['files']if f['name']=='visible-target-attribution.json');b=zlib.decompress(base64.b64decode(q['data']));assert H(b)==q['sha256'];targetData=json.loads(b);targets={x['id']:np.asarray(x['faceIndices'],int)for x in targetData['rows']}
def arr(row,k,dtype,shape=None):
 p=row['files'][k];b=(W/p['name']).read_bytes();assert H(b)==p['sha'] and len(b)==p['bytes'];a=np.frombuffer(b,dtype);return a.reshape(shape) if shape else a
def area(x,F):return N(np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]]))
def vol(x,F):
 q=(x-x.mean(0))[F];return np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6
def defic(a):return np.maximum(.5-a,0)+np.maximum(a-2,0)
def q5(a):return [float(a.min()),float(np.quantile(a,.05)),float(np.median(a)),float(np.quantile(a,.95)),float(a.max())] if len(a) else None
def stretches(X,Y,F):
 # Tangent 2D rest basis, map its two orthonormal axes into posed 3D.
 u=X[F[:,1]]-X[F[:,0]];v=X[F[:,2]]-X[F[:,0]];l=N(u);e=u/l[:,None];d=(v*e).sum(1);h=N(v-d[:,None]*e);assert np.all(l>0) and np.all(h>0)
 a=(Y[F[:,1]]-Y[F[:,0]])/l[:,None];b=(Y[F[:,2]]-Y[F[:,0]]-d[:,None]*a)/h[:,None];p=np.stack([a,b],2);sv=np.linalg.svd(p,compute_uv=False);return sv
class Bone:
 def __init__(self,id,file,rig):
  r=vtk.vtkSTLReader();r.SetFileName(str(AT/file));r.Update();poly=vtk.vtkPolyData();poly.DeepCopy(r.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14),1.70/s+xyz[:,2]-1341,xyz[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pts);self.d=vtk.vtkImplicitPolyDataDistance();self.d.SetInput(poly);self.id=id;self.rot=Rotation.from_quat(rig['q']);self.p=np.array(rig['p'])/s;self.rest=np.array(rig['rest'])/s;self.lo=v.min(0);self.hi=v.max(0)
 def signed(self,z,pose=True):
  if pose:z=self.rot.inv().apply(z-self.p)+self.rest
  d=N(np.maximum(np.maximum(self.lo-z,z-self.hi),0));ix=np.flatnonzero(d<=0)
  for i in ix:d[i]=self.d.EvaluateFunction(z[i])
  return d
out={'scope':__doc__,'stageReceiptSHA':H((W/'receipt.json').read_bytes()),'sourceReceiptSHA':H((A/'receipt.json').read_bytes()),'targetProofSHA':m['payloadSha256'],'rows':[],'releaseReady':False}
for pp in rec['stage']:
 angle=pp['angle'];old=next(x for x in prior['poses']if x['fullPose']['elev']==angle);assert pp['bones']==old['bones']
 bones={k:Bone(k,f,pp['bones'][k])for k,f in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
 for row in pp['rows']:
  id=row['id'];o=next(x for x in old['rows']if x['id']==id)
  for k in ('rest','faces','weights','lane','material'):assert row['files'][k]['sha']==o[k]['sha'],(angle,id,k)
  assert row['files']['stock']['sha']==o['positions']['sha'],(angle,id,'stock',row['files']['stock']['sha'],o['positions']['sha'])
  X=arr(row,'rest','<f4',(-1,3)).astype(float)/s;F=arr(row,'faces','<u4',(-1,3)).astype(int);w=arr(row,'weights','<f4');Q=arr(row,'stock','<f4',(-1,3));Y0=Q.astype(float)/s;pin=(w==0)|(w==1);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);Ar=area(X,F);assert Ar.min()>0 and L.min()>0
  a0=area(Y0,F)/Ar;e0=N(Y0[E[:,1]]-Y0[E[:,0]])/L;da0=defic(a0);de0=defic(e0);V=vol(X,F);T=targets.get(id,np.array([],int));te=np.unique(np.sort(F[T][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);tv=np.unique(F[T]) if len(T)else np.array([],int)
  result={'angle':angle,'id':id,'pins':int(pin.sum()),'vertices':len(X),'faces':len(F),'sameStockSHA':o['positions']['sha'],'fieldMethod':row['fieldMethod'],'hasContact':row['hasContact'],'targetFaces':len(T),'targetVertices':len(tv),'targetWeightQuantiles':q5(w[tv]),'targetLaneQuantiles':q5(arr(row,'lane','<f4')[tv]),'targetMaterialQuantiles':q5(arr(row,'material','<f4')[tv]),'variants':[]}
  for k in row['files']:
   if k in ('rest','faces','weights','lane','material'):continue
   q=arr(row,k,'<f4',(-1,3));Y=q.astype(float)/s;a=area(Y,F)/Ar;e=N(Y[E[:,1]]-Y[E[:,0]])/L;da=defic(a);de=defic(e);z={'variant':k,'sha':row['files'][k]['sha'],'pinExact':bool(np.array_equal(q[pin],Q[pin])),'areaBad':int((da>0).sum()),'edgeBad':int((de>0).sum()),'newArea':int(((da>0)&(da0==0)).sum()),'newEdge':int(((de>0)&(de0==0)).sum()),'worseArea':int((da>da0+1e-5).sum()),'worseEdge':int((de>de0+1e-5).sum()),'areaDef':float(da.sum()),'edgeDef':float(de.sum()),'volumeRatio':float(vol(Y,F)/V),'maxMoveMm':float(N(Y-Y0).max()),'targetAreaRatioQuantiles':q5(a[T]),'targetAreaDef':float(da[T].sum()),'targetAreaBad':int((da[T]>0).sum())}
   if len(T):
    sv=stretches(X,Y,F[T]);z['targetPrincipalMaxQuantiles']=q5(sv[:,0]);z['targetPrincipalMinQuantiles']=q5(sv[:,1]);z['targetMoveMm']=float(N(Y[tv]-Y0[tv]).max())
   result['variants'].append(z)
  # Diagnostic bone samples at actual visible face vertices/centers/edges, only
  # for best target strain variant and baseline; whole-muscle contacts separate.
  if angle==90 and len(T):
   def sample(y):return np.r_[y[tv],y[F[T]].mean(1),y[te].mean(1)]
   source=sample(X);baseline=sample(Y0);srcD={k:np.maximum(-b.signed(source,False),0)for k,b in bones.items()};baseD={k:np.maximum(-b.signed(baseline),0)-srcD[k]for k,b in bones.items()}
   for rr in sorted(result['variants'],key=lambda x:x['targetAreaDef'])[:3]+[result['variants'][0]]:
    y=arr(row,rr['variant'],'<f4',(-1,3)).astype(float)/s;p=sample(y);rr['targetBoneSample']={}
    for k,b in bones.items():
     d=np.maximum(-b.signed(p),0)-srcD[k];rr['targetBoneSample'][k]={'newGT01':int((d>.1).sum()),'worse':int((d>np.maximum(.1,baseD[k])+1e-6).sum()),'maxMm':float(d.max(initial=0))}
  out['rows'].append(result);print('CONTROL_COMPARE',json.dumps(result,separators=(',',':')),flush=True);(W/'independent-review.json').write_text(json.dumps(out,indent=2))
out['complete']=len(out['rows'])==6;(W/'independent-review.json').write_text(json.dumps(out,indent=2));assert out['complete']
