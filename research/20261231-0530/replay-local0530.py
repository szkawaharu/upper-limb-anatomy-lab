"""Replay compact or helical local scalar chart from saved coefficients on
unchanged exact source and actual rig. Compare all source vertices, native
Float32 output and exact owner bytes with previously measured candidates."""
from pathlib import Path
import json,numpy as np,gzip,hashlib,sys
from scipy.spatial.transform import Rotation
O=Path('work0530/results');old=Path('work0500/results');R=Path('/tmp/stock-trap-high0330/reference');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();base=json.load(open(old/'chartbest0500.json'));sel=base['selected'];terms=np.array(sel['terms']);coef=np.array(sel['params']);ctr=np.array(base['sourceCenterMm']);scale=np.array(base['sourceScaleMm']);rig0=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower']
def smoothclip(v):
 t=np.clip(v,0,1)
 for upper in (False,True):
  a=1-v if upper else v;m=(a>0)&(a<.015);u=a[m]/.015;val=.015*(6*u**3-8*u**4+3*u**5);t[m]=1-val if upper else val
 return t
def chart(X,d):
 z=(X-ctr)/scale;p=np.stack([z**i for i in range(7)],axis=2);A=np.ones((len(z),len(terms)))
 for j in range(3):A*=p[:,j,terms[:,j]]
 raw=A@coef;extra=np.zeros(len(X));c0=np.array(d['coefs']);rad=np.array(d['radiiMm'])
 if 'coordinateFrame'in d:
  q=d['coordinateFrame'];axis=np.array(q['axis']);pitch=q['pitchMm'];center=np.array(q['centerMm']);ex=np.array(q['ex']);ey=np.array(q['ey']);P=X-center;z=P@axis;rv=P-z[:,None]*axis;rho=np.linalg.norm(rv,axis=1);aa=np.arctan2(rv@ey,rv@ex);uv=np.c_[rho,z-pitch*aa];v=np.clip((np.abs(aa)-q['plateauRad'])/(q['widthRad']-q['plateauRad']),0,1);taper=1-v**3*(10-15*v+6*v*v);C=np.array(d['centersInvariantMm'])
 else:uv=X;C=np.array(d['centersMm']);taper=np.ones(len(X))
 for c,r,w in zip(C,rad,c0):
  q=np.linalg.norm(uv-c,axis=1)/r;m=(q<1)&(taper>0);extra[m]+=w*(1-q[m])**4*(1+4*q[m])*taper[m]
 return smoothclip(raw+extra)
def mappts(X,t,a):
 b=next(q['bones']['scapula']for q in rig0['stockFrames']if q['angle']==a and q['yaw']==315);rot=Rotation.from_quat(b['q']);r0=np.array(b['rest'])/S;p=np.array(b['p'])/S;om=rot.as_rotvec();d=p-r0;theta=np.linalg.norm(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V=np.eye(3)+(1-np.cos(theta))/theta**2*K+(theta-np.sin(theta))/theta**3*K2;vel=np.linalg.solve(V,d);R0=Rotation.from_rotvec(t[:,None]*om);ta=t[:,None,None];tv=(ta*np.eye(3)+(1-np.cos(theta*ta))/theta**2*K+(theta*ta-np.sin(theta*ta))/theta**3*K2)@vel;Y=R0.apply(X-r0)+r0+tv
 return (Y*S).astype('<f4')
reports=[]
for tag in sys.argv[1:]:
 d=json.load(open(O/(tag+'.json')));rows=[]
 for k in keys:
  X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');pin=(w==0)|(w==1);t=chart(X,d);assert np.array_equal(t[pin],w[pin])
  for a in (30,60,90,135):
   Y=mappts(X,t,a);root=R.parent if a==135 else Path('/tmp/stock-trap0330');ref=np.fromfile(root/f'{k}-{a}.f32','<f4').reshape(-1,3);e=np.linalg.norm(Y[pin].astype(float)-ref[pin].astype(float),axis=1)/S;assert e.max(initial=0)<.001;Y[pin]=ref[pin];expect=np.fromfile(O/f'{k}-{tag}-{a}.f32','<f4').reshape(-1,3);row={'tag':tag,'muscle':k,'angle':a,'expectedSHA':H(expect.tobytes()),'replaySHA':H(Y.tobytes()),'exactFloat32':bool(np.array_equal(Y,expect)),'differentVertices':int(np.any(Y!=expect,axis=1).sum()),'maxDeltaMm':float(np.linalg.norm(Y.astype(float)-expect,axis=1).max()/S),'ownerBytesExact':bool(np.array_equal(Y[pin],ref[pin]))};rows.append(row)
 print(tag,'exact',sum(r['exactFloat32']for r in rows),'/',len(rows),'maxDelta',max(r['maxDeltaMm']for r in rows),flush=True);reports+=rows
(O/'local-replay0530.json').write_text(json.dumps({'scope':__doc__,'rows':reports,'releaseReady':False},indent=2))
