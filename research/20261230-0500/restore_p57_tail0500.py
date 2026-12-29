"""Exact replay of the archived p57 high chart; all output NPZ identities pinned.
Run in the staged archive root. Does not infer absent geometry."""
from pathlib import Path as P
import hashlib,numpy as np,json
from scipy.spatial.transform import Rotation
H=lambda b:hashlib.sha256(b).hexdigest()
J=lambda p:json.load(open(p))
D=P('user-review-1222/0730');W=P('recovery1228-0100/work/p57-tail')
basePath=D/'0900-p57-0-79.5-merged-geometry.npz'; assert hashlib.file_digest(open(basePath,'rb'),'sha256').hexdigest()=='56b0e6953c9ad851ff0b7ff7c6cb31ba03fbbab0fe8768a827e79ce98147dc8e'
a=np.load(basePath);X=a['rest']+a['center'];q0=a['nodesWorldFloat32'][-1];wPath=D/'0930-nearby-plane-fixed-weight.npz';assert H(wPath.read_bytes())=='3b43f7147e53e3e0f2094b6ad84a4035a269b7dd1d4020906090ac250cb85ce4'
w=np.load(wPath)['weight'];C=np.where(w==0,1,np.where(w==1,2,0));s=.00555
rig=J(D/'2100-native-p57-55-90-exact-rig.json');R={round(x['elev']*32):x['bones']for x in rig['rows']};d=J(W/'1700-combined90-build.json');m=J(W/'ac-1700-combined90-manifest.json');assert H((W/'ac-1700-combined90-manifest.json').read_bytes())==d['manifestSHA']
raw=(W/'combined90-trap-tail.bin').read_bytes();assert H(raw)==d['tailSHA']=='758ddebd9530e4357c1b11d2fff54837ab46ffc74d8a641662ffc666c0f049e2'
base=np.frombuffer(raw,'<u4',count=len(C)*3).reshape(-1,3);k=d['frames'];off=np.frombuffer(raw,'<u4',count=k+1,offset=base.nbytes);rec=np.frombuffer(raw,'<u4',offset=base.nbytes+off.nbytes).reshape(-1,4);assert off[-1]==len(rec)==d['records'];angles=np.array(m['charts']['trap']['angles']);A=angles[angles>=d['tailStart']];assert len(A)==k
rows=J(P('recovery1100/work/1100-qualified-shoulder-chain.json'))['rows']
def frame(e):
 i=np.searchsorted(A,e);assert A[i]==e;q=base.copy();r=rec[off[i]:off[i+1]];assert (C[r[:,0]]==0).all();q[r[:,0]]=r[:,1:];v=q.view('<f4');assert H(v[C==0].tobytes())==d['freeFrameSHA'][i]
 b=R[round(e*32)]['clavicle'];v[C==1]=q0[C==1];v[C==2]=((Rotation.from_quat(b['q']).apply(X[C==2]-np.array(b['rest'])/s)+np.array(b['p'])/s)*s).astype('<f4')
 return v
out=[]
for r in rows:
 p=P(r['file']);A0=np.arange(r['range'][0],r['range'][1]+1e-8,1/32);Q=np.stack([frame(float(e))for e in A0]);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_suffix('.restore-test.npz')
 np.savez_compressed(q,rest=a['rest'],sourceFaces=a['sourceFaces'],sourceTriangleParent=a['sourceTriangleParent'],center=a['center'],anglesDeg=A0,nodesWorldFloat32=Q);h=hashlib.file_digest(open(q,'rb'),'sha256').hexdigest();print('rebuild',p.name,h,r['SHA'],h==r['SHA'],flush=True);assert h==r['SHA']
 if p.exists():assert hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()==h;q.unlink()
 else:q.rename(p)
 out.append(dict(file=str(p),actualSHA=h,expectedSHA=r['SHA'],exact=True))
(W/'full-chain-replay-receipt0500.json').write_text(json.dumps(dict(tailSHA=d['tailSHA'],recovered=out,releaseReady=False),indent=2))
