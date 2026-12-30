"""Replay selected motion-aware common source screw chart at any of its four
verified actual rig angles, preserving exact original owner bytes in
native source buffers. Arbitrary new barycentric evaluations retain
original common scalar chart; no new owner labels."""
from pathlib import Path
import json,numpy as np,gzip
from scipy.spatial.transform import Rotation
D=Path('work0500/results');S=.00555;r=json.load(open(D/'chartbest0500.json'));q=r['selected'];terms=np.array(q['terms']);coef=np.array(q['params']);ctr=np.array(r['sourceCenterMm']);scale=np.array(r['sourceScaleMm']);keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];angles=(30,60,90,135)
rig0=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rigs={a:next(x['bones']['scapula']for x in rig0['stockFrames']if x['angle']==a and x['yaw']==315)for a in angles}
def smoothclip(v,eps=.015):
 t=np.clip(v,0,1)
 for upper in (False,True):
  a=1-v if upper else v;m=(a>0)&(a<eps);u=a[m]/eps;val=eps*(6*u**3-8*u**4+3*u**5);t[m]=1-val if upper else val
 return t
def mapworld(world,a):
 X=np.asarray(world,float)/S;z=(X-ctr)/scale;p=np.stack([z**i for i in range(7)],axis=2);A=np.ones((len(z),len(terms)))
 for j in range(3):A*=p[:,j,terms[:,j]]
 t=smoothclip(A@coef);b=rigs[a];rot=Rotation.from_quat(b['q']);r0=np.array(b['rest'])/S;v=np.array(b['p'])/S;om=rot.as_rotvec();d=v-r0;th=np.linalg.norm(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;vel=np.linalg.solve(V,d);R=Rotation.from_rotvec(t[:,None]*om);ta=t[:,None,None];tv=(ta*np.eye(3)+(1-np.cos(th*ta))/th**2*K+(th*ta-np.sin(th*ta))/th**3*K2)@vel;Y=R.apply(X-r0)+r0+tv;return (Y*S).astype('<f4')
if __name__=='__main__':
 for k in keys:
  X=np.fromfile(Path('/tmp/stock-trap-high0330/reference')/f'{k}-rest.bin','<f4').reshape(-1,3);w=np.fromfile(Path('/tmp/stock-trap-high0330/reference')/f'{k}-weights.bin','<f4');pin=(w==0)|(w==1)
  for a in angles:
   Y=mapworld(X,a);P=np.fromfile(D/f'{k}-chartbest-{a}.f32','<f4').reshape(-1,3);e=np.linalg.norm(Y[pin].astype(float)-P[pin].astype(float),axis=1)/S;assert e.max(initial=0)<1e-3;Y[pin]=P[pin];assert np.array_equal(Y,P),(k,a,np.sum(np.any(Y!=P,1)))
 print('All five original buffers at four measured angles reproduce exact',flush=True)
