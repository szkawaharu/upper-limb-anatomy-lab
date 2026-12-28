"""Posterior deltoid source attachment proximity diagnostic, not anatomical proof."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
D=P('recovery1229-0530');A=P('recovery1229-0430/p53');O=P('recovery1229-0630');s=.00555
N=np.load(D/'link-restsafe/v60DeltPost-link.npz');V=N['positionsMm'];mapping=N['clusterIndices'];R=json.load(open(A/'receipt.json'));pose=next(x for x in R['source']if x['elev']==101);p=next(x for x in pose['rows']if x['id']=='v60DeltPost')
b=(A/p['weights']['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==p['weights']['sha'];w=np.frombuffer(b,'<f4')[mapping]
AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
src=(D/'fixed_contact0530.py').read_text();exec(compile(src[src.index('class Bone:'):src.index('rows=[]')],'Bone helper','exec'))
bones={k:Bone(fn,pose['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
Y=np.fromfile(D/'restsafe-actual/101-v60DeltPost-linear.f32','<f4').reshape(-1,3).astype(float)/s;C=np.fromfile(O/'refresh/101-kv85.0.f32','<f4').reshape(-1,3).astype(float)/s
q=lambda a:np.quantile(a,[0,.1,.25,.5,.75,.9,1]).tolist()
rows=[]
for tag,sel in [('lowest_1pct',w<=np.quantile(w,.01)),('lowest_5pct',w<=np.quantile(w,.05)),('w_below_.1',w<.1),('w_below_.2',w<.2),('exact_insertion',w==1)]:
 if not sel.any():continue
 r={'group':tag,'vertices':int(sel.sum()),'weightQuantiles':q(w[sel]),'source':{},'linear':{},'candidate':{}}
 for k,b in bones.items():
  x=b.signed(V[sel],False,1e6);y=b.signed(Y[sel],True,1e6);z=b.signed(C[sel],True,1e6)
  for key,v in [('source',x),('linear',y),('candidate',z)]:
   r[key][k]={'signedMm':q(v),'absWithin1mm':int((abs(v)<=1).sum()),'absWithin5mm':int((abs(v)<=5).sum())}
 rows.append(r);print(json.dumps(r),flush=True)
res={'scope':__doc__,'exactOriginPins':int((w==0).sum()),'exactInsertionPins':int((w==1).sum()),'minWeight':float(w.min()),'maxWeight':float(w.max()),'sourceDefinition':p.get('definition'),'rows':rows,'releaseReady':False};(O/'posterior-origin-audit.json').write_text(json.dumps(res,indent=2))

# Compare low-weight proxy region to scapula rigid transform without declaring these points fixed.
b=pose["meta"]["bones"]["scapula"];S=Rotation.from_quat(b["q"]).apply(V-np.array(b["rest"])/s)+np.array(b["p"])/s
rr=[]
for qq in [.01,.05]:
 sel=w<=np.quantile(w,qq);rr.append({"quantile":qq,"count":int(sel.sum()),"linearMmQuantile":np.quantile(np.linalg.norm(Y[sel]-S[sel],axis=1),[0,.5,.9,1]).tolist(),"candidateMmQuantile":np.quantile(np.linalg.norm(C[sel]-S[sel],axis=1),[0,.5,.9,1]).tolist()})
res["scapulaRigidDisplacement"]=rr;(O/"posterior-origin-audit.json").write_text(json.dumps(res,indent=2))
