"""Independent coefficient replay for original middle or common mid/post
deltoid scalar chart, exact original source/rig and prior stock owner bytes.
Track new scalar clamp zones separately from owner labels; not clinical."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys
from scipy.spatial.transform import Rotation
O=Path('work0600/results');R=Path('/tmp/stock-trap0330/reference');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();rig=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));angles=(30,60,90,135,171)
def clip(v):
 t=np.clip(v,0,1)
 for upper in (False,True):
  a=1-v if upper else v;m=(a>0)&(a<.015);u=a[m]/.015;val=.015*(6*u**3-8*u**4+3*u**5);t[m]=1-val if upper else val
 return t
def mapworld(X,t,a,ctr):
 b=next(q['bones']for q in rig['stockFrames']if q['angle']==a and q['yaw']==315);A=b['scapula'];B=b['humerus'];RA=Rotation.from_quat(A['q']);RB=Rotation.from_quat(B['q']);ta=np.array(A['p'])/S-RA.apply(np.array(A['rest'])/S);tb=np.array(B['p'])/S-RB.apply(np.array(B['rest'])/S);Rrel=RA.inv()*RB;trans=RA.inv().apply(tb-ta);r0=ctr;d=Rrel.apply(r0)+trans-r0;om=Rrel.as_rotvec();th=np.linalg.norm(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;vel=np.linalg.solve(V,d);q=Rotation.from_rotvec(t[:,None]*om);s=t[:,None,None];tv=(s*np.eye(3)+(1-np.cos(th*s))/th**2*K+(th*s-np.sin(th*s))/th**3*K2)@vel;Y=RA.apply(q.apply(X-r0)+r0+tv)+ta;return (Y*S).astype('<f4')
rows=[];sats=[]
for tag in sys.argv[1:]:
 d=json.load(open(O/(tag+'.json')));terms=np.array(d['terms']);coef=np.array(d['selected']['params']);ctr=np.array(d['sourceCenterMm']);scale=np.array(d['sourceScaleMm']);keys=['v60DeltMid','v60DeltPost']if 'coupled'in tag else ['v60DeltMid']
 for k in keys:
  X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');z=(X-ctr)/scale;p=np.stack([z**i for i in range(7)],axis=2);A=np.ones((len(z),len(terms)))
  for j in range(3):A*=p[:,j,terms[:,j]]
  t=clip(A@coef);pin=(w==0)|(w==1);assert np.array_equal(t[pin],w[pin]);sat={'tag':tag,'muscle':k,'originalZero':int((w==0).sum()),'originalOne':int((w==1).sum()),'newClampZero':int(((w>0)&(t==0)).sum()),'newClampOne':int(((w<1)&(t==1)).sum()),'sourceHighWeightCount':int((w>.8).sum()),'newClampOneOriginallyHigh':int(((w>.8)&(w<1)&(t==1)).sum())};sats.append(sat);print(sat,flush=True)
  for a in angles:
   Y=mapworld(X,t,a,ctr);root=R.parent if a<=90 else Path('/tmp/stock-trap-high0330');ref=np.fromfile(root/f'{k}-{a}.f32','<f4').reshape(-1,3);assert np.linalg.norm(Y[pin].astype(float)-ref[pin].astype(float),axis=1).max(initial=0)/S<.001;Y[pin]=ref[pin];expect=np.fromfile(O/f'{k}-{tag}-{a}.f32','<f4').reshape(-1,3);q={'tag':tag,'muscle':k,'angle':a,'expectedSHA':H(expect.tobytes()),'replaySHA':H(Y.tobytes()),'exactFloat32':bool(np.array_equal(Y,expect)),'differentVertices':int(np.any(Y!=expect,axis=1).sum()),'maxDeltaMm':float(np.linalg.norm(Y.astype(float)-expect,axis=1).max()/S),'ownerBytesExact':bool(np.array_equal(Y[pin],ref[pin]))};rows.append(q)
 print(tag,'exact',sum(x['exactFloat32']for x in rows if x['tag']==tag),'/',sum(x['tag']==tag for x in rows),flush=True)
(O/'deltoid-replay0600.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'saturationDiagnostics':sats,'releaseReady':False},indent=2))
