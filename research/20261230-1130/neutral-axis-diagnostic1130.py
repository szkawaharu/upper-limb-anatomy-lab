"""Axis-invariant ambient rotation feasibility at original control zero.
The 14-degree model humerus rotation is a rigid transform, not measured
anatomical motion. Source owner constraints explicitly separated."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
P=Path('/tmp/native-lat-field0200');D=Path('../../work1130/results');m=json.load(open(P/'manifest.json'));S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');rig=json.load(open('../../work1100/results/rig-low-full1100.json'))['0'];h=rig['humerus'];rot=Rotation.from_quat(h['q']);rv=rot.as_rotvec();theta=N(rv);axis=rv/theta;center=np.array(h['rest'])/S;p=np.array(h['p'])/S;assert N(p-center)<1e-10
y=X-center;z=y@axis;r=N(y-z[:,None]*axis);a=np.c_[r,z]
# Source signed humeral distances were independently calculated in the prior turn.
q=np.load('../../work1100/results/neutral-humerus-distance-fixed1100.npz');assert str(q['sourceSHA'])==H(rd('sourceFloat32').tobytes());d=q['sourceSigned'];assert len(d)==len(X)
rows=[]
for mode in ['fixed','slide']:
 other=pins[(owners==0)|((owners==1)&(mode=='fixed'))];hum=pins[owners==2];tree=cKDTree(a[other]);d0,j=tree.query(a[hum]);print(mode,'min owner r/z separation',d0.min(),'p10',np.quantile(d0,.1),'close',int((d0<1).sum()),flush=True)
 for radius in [0,2,5,10,20,25,30]:
  ids=np.unique(np.r_[hum,np.flatnonzero(d<=radius)]);ds,i=cKDTree(a[ids]).query(a[other]);row={'mode':mode,'nearBoneRadiusMm':radius,'nearBoneNodes':len(ids),'minAxisSeparationMm':float(ds.min()),'p10':float(np.quantile(ds,.1)),'fixedInNearSet':int(np.isin(other,ids).sum()),'fixedAxisClose':int((ds<1).sum()),'closestFixedID':int(other[ds.argmin()]),'closestNearID':int(ids[i[ds.argmin()]])};rows.append(row);print(row,flush=True)
(D/'neutral-axis-diagnostic1130.json').write_text(json.dumps({'scope':__doc__,'thetaDeg':float(np.degrees(theta)),'axis':axis.tolist(),'centerMm':center.tolist(),'rows':rows,'releaseReady':False},indent=2))
np.savez_compressed(D/'neutral-axis-coordinates1130.npz',rz=a,axis=axis,center=center,theta=theta)
