"""Reusable harmonic owner correction basis for common-grid interpolation.
At each measured bone rig, affine correction maps are computed from true
owner transforms, no owner remapping or numerical guess. Eight scalar
basis fields replace solving 65 boundary vectors per pose. At source pin
nodes exact rigid values are snapped. No claim of material/contact/time
continuity or browser speed; test separate at real measured poses."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.spatial.transform import Rotation,Slerp
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
D=Path('../grid1400');G=Path('../grid0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
aTag='direct-neighbor-postant-guard0000';bTag='direct-broad-normal0000';a=np.load(D/(aTag+'.npz'));b=np.load(D/(bTag+'.npz'));assert all(np.array_equal(a[k],b[k])for k in ['lo','n','step','pinScapula','pinHumerus'])
n=a['n'];h=float(a['step']);N=len(a['field']);I=np.indices(tuple(n)).reshape(3,-1).T;X=I*h+a['lo'];c=X.mean(0);scale=np.maximum(np.ptp(X,axis=0)/2,1)
pin=[a['pinScapula'],a['pinHumerus']];pins=np.union1d(*pin);assert len(pins)==sum(map(len,pin));free=np.setdiff1d(np.arange(N),pins)
B=np.zeros((N,8))
for g,ix in enumerate(pin):B[ix,4*g:4*g+4]=np.c_[np.ones(len(ix)),(X[ix]-c)/scale]
idx=np.arange(N).reshape(tuple(n));edges=[]
for s in range(3):
 l=[slice(None)]*3;r=l.copy();l[s]=slice(None,-1);r[s]=slice(1,None);edges.append(np.c_[idx[tuple(l)].ravel(),idx[tuple(r)].ravel()])
i,j=np.concatenate(edges).T;A=coo_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,i])),shape=(N,N)).tocsr();L=diags(np.asarray(A.sum(1)).ravel())-A;f=splu(L[free][:,free].tocsc());B[free]=f.solve(-L[free][:,pins]@B[pins]);res=np.max(np.abs((L@B)[free]));assert res<1e-10
sr=json.load(open('/tmp/stock-midpoint0030/receipt.json'));assert sr['allPassed'];rig={p['angle']:p['meta']['bones']for p in sr['poses']}
def aff(q):
 R=Rotation.from_quat(q['q']).as_matrix();t=np.array(q['p'])/S-R@np.array(q['rest'])/S;return R,t
def evaluate(rigNow,t):
 coef=[];Y=(1-t)*a['field']+t*b['field']
 for key,ix in zip(['scapula','humerus'],pin):
  R0,p0=aff(rig[134.5][key]);R1,p1=aff(rig[135][key]);Ra,pa=aff(rigNow[key]);dr=Ra-(1-t)*R0-t*R1;dt=pa-(1-t)*p0-t*p1
  coef.append(np.vstack([dr@c+dt,(dr*scale[None,:]).T]))
 V=Y+B@np.vstack(coef)
 for k,ix in zip(['scapula','humerus'],pin):
  q=rigNow[k];want=Rotation.from_quat(q['q']).apply(X[ix]-np.array(q['rest'])/S)+np.array(q['p'])/S;V[ix]=want
 return V,Y
# Compare with independent direct Laplace solve and measured actual midpoint.
v0,_=evaluate(rig[134.5],0);v1,_=evaluate(rig[135],1);vm,ym=evaluate(rig[134.75],.5)
ref=np.load(D/'midpoint134p75-harmonic0030.npz')['field'];errs=[float(np.max(np.abs(v0-a['field']))),float(np.max(np.abs(v1-b['field']))),float(np.max(np.abs(vm-ref)))];assert max(errs)<1e-10
# Actual measured midpoint vs slerp ONLY at this one observed rig.
rigErrors={}
for k in rig[134.75]:
 q=Slerp([0,1],Rotation.from_quat([rig[134.5][k]['q'],rig[135][k]['q']]))(.5);v=Rotation.from_quat(rig[134.75][k]['q']);rigErrors[k]={'slerpAngularDifferenceDeg':float(np.rad2deg((q.inv()*v).magnitude())),'midpointPivotDifference':float(np.max(np.abs(.5*(np.asarray(rig[134.5][k]['p'])+np.asarray(rig[135][k]['p']))-np.array(rig[134.75][k]['p']))))}
out=dict(scope=__doc__,endpoint134p5=aTag,endpoint135=bTag,gridNodes=N,basisFields=8,basisSHA=H(B.tobytes()),sourceGridSHA=H(X.tobytes()),ownerPinSHA=H(pins.tobytes()),laplacianResidual=float(res),endpointAndMeasuredMidDifferenceMm=errs,midOwnerCorrectionMaxMm=float(np.linalg.norm(vm-ym,axis=1).max()),observedMeasuredMidRigDifference=rigErrors,releaseReady=False)
(G/'owner-basis0030.json').write_text(json.dumps(out,indent=2));print(out)
