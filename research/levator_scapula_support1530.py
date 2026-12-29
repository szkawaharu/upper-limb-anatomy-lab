"""Actual stock levator source-to-scapula support audit. No new pins.
A bone-near source sample is not anatomical attachment proof."""
from pathlib import Path as P
import json,hashlib,vtk,numpy as np
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
R=P('research');A=next(x.parent for x in P('/tmp/stock1500').rglob('receipt.json'));O=P('test-results/v077-levator-scapula-support1530');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest();s=.00555
receipt=json.load(open(A/'receipt.json'));pose=next(x for x in receipt['poses']if x['fullPose']['elev']==90);assert receipt['complete'] and len(pose['rows'])==17
row=next(x for x in pose['rows']if x['id']=='v58Levator')
def read(k,dt='<f4'):
 f=row[k];b=(A/f['file']).read_bytes();assert H(b)==f['sha'] and len(b)==f['bytes'];return np.frombuffer(b,dt)
X=read('rest').reshape(-1,3).astype(float)/s;Y=read('positions').reshape(-1,3).astype(float)/s;w=read('weights').astype(float);assert len(X)==len(w)==len(Y)
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
b=Bone('FMA13395.stl',pose['bones']['scapula']);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(b.poly);loc.BuildLocator()
near=np.empty_like(X);distance=np.empty(len(X))
for j,x in enumerate(X):
 p=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);d=vtk.reference(0.);loc.FindClosestPoint(x,p,ci,si,d);near[j]=p;distance[j]=float(d)**.5
rig=pose['bones']['scapula'];expected=(Rotation.from_quat(rig['q']).apply(X*s-np.array(rig['rest']))+rig['p'])/s
err=np.linalg.norm(Y-expected,axis=1);move=np.linalg.norm(Y-X,axis=1)
summary={'vertices':len(X),'weightMinMax':[float(w.min()),float(w.max())],'exactTrunk':int((w==0).sum()),'exactScapula':int((w==1).sum()),'over.9':int((w>.9).sum()),'weightQuantiles':np.quantile(w,[0,.1,.5,.9,.99,1]).tolist(),'nearestBoneDistanceQuantilesMm':np.quantile(distance,[0,.01,.05,.1,.5,1]).tolist(),'definition':row.get('definition',None)}
print('LEV_STOCK_SUPPORT',json.dumps(summary),flush=True)
rows=[]
for th in [1.,2.,3.,5.,10.]:
 m=distance<=th
 r={'sourceDistanceToScapulaMm':th,'samples':int(m.sum()),'exactTrunk':int(((w==0)&m).sum()),'exactScapula':int(((w==1)&m).sum()),'over.9':int(((w>.9)&m).sum())}
 if m.any():r.update({'weightRange':[float(w[m].min()),float(w[m].max())],'scapularRigidErrorQuantilesMm':np.quantile(err[m],[0,.1,.5,.9,1]).tolist(),'actualMotionQuantilesMm':np.quantile(move[m],[0,.5,1]).tolist(),'sourceNearestBoneBoundsMm':[near[m].min(0).tolist(),near[m].max(0).tolist()]})
 rows.append(r);print('LEV_SCAPULA_NEAR',json.dumps(r),flush=True)
O.joinpath('receipt.json').write_text(json.dumps({'scope':__doc__,'summary':summary,'rows':rows,'releaseReady':False},indent=2))
