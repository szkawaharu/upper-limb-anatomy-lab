"""Compare actual 135-degree stock LAT/humerus visible source-gap witnesses
with the original common humeral model pins in BOTH fixed and sliding
research hypotheses. Nearest rigid pin gives a conditional distance upper
bound for any exact model containing the pin at the same measured rig.
Pin provenance is model evidence, NOT a new anatomical footprint; no
claim about sign, collision, shape, high-angle candidate or release."""
import numpy as np,json,gzip,hashlib,sys
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
P=Path(sys.argv[1]);J=Path(sys.argv[2]);O=Path(sys.argv[3]);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
z=np.load(P);s=json.load(open(J));assert H(P.read_bytes())==s['sourceArchiveSHA']
X=z['X'];labels=z['labels'];pins=[];owner=[]
for k,r in s['sheet'].items():
 i=np.flatnonzero(labels==int(k));assert H(X[i].tobytes())==r['sourceX']
 pins.extend(i[r['fixed']].tolist());owner.extend(r['owners'])
pins=np.asarray(pins);owner=np.asarray(owner);assert dict(zip(*np.unique(owner,return_counts=True)))=={0:619,1:38,2:220}
hp=pins[owner==2];Hx=X[hp];assert len(np.unique(hp))==220
r=json.load(open('/tmp/stock-broad0300/receipt.json'));rig=next(x for x in r['poses']if x['angle']==135)['meta']['bones']['humerus']
def tr(a):return Rotation.from_quat(rig['q']).apply(a-np.array(rig['rest'])/S)+np.array(rig['p'])/S
w=json.load(gzip.open('research/20270101-0600/source-relative-gap-witness0600.json.gz'));a=[q for q in w if q['bone']=='humerus'and q['sourceNearestMuscle']=='v59Lat'];assert len(a)==111
A=np.array([q['boneSourceMm']for q in a]);B=tr(A);assert np.max(abs(B-np.array([q['bonePosedMm']for q in a])))<1e-8
d,i=cKDTree(Hx).query(A);p=tr(Hx[i]);err=np.linalg.norm(p-B,axis=1);assert np.max(abs(d-err))<1e-8
stock=np.array([q['sameSourceMusclePoseDistanceMm']for q in a]);improve=stock-err
def summ(x):return dict(min=float(np.min(x)),median=float(np.median(x)),max=float(np.max(x)))
out=dict(scope=__doc__,sourceArchiveSHA=s['sourceArchiveSHA'],commonHumeralPins=len(hp),witnesses=len(a),stockActualUnsigned=summ(stock),conditionalExactOwnerDistanceUpperBound=summ(err),guaranteedUnsignedUpperBoundReductionIfExactPinsPresent=summ(improve),moreThan1mmReduction=int((improve>1).sum()),moreThan3mmReduction=int((improve>3).sum()),upperBoundWithin1mm=int((err<=1).sum()),upperBoundWithin2mm=int((err<=2).sum()),rows=[dict(view=q['yaw'],pixel=q['pixel'],sourceBonePoint=A[j].tolist(),commonHumeralPin=int(hp[i[j]]),sourcePinPoint=Hx[i[j]].tolist(),expectedRigidPosedPin=p[j].tolist(),actualStockDistanceMm=float(stock[j]),conditionalPinUpperBoundMm=float(err[j]))for j,q in enumerate(a)],releaseReady=False)
(O/'lat-common-owner-gap-bound0630.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k not in ['scope','rows']})
