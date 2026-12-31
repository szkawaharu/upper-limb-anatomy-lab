"""Research lower trapezius display morph on common exact H16 source LOD.
For each source child, linearly interpolated triangle edge cross product
is quadratic; summing these gives the exact unnormalised smooth vertex
normal polynomial. Verify against independent direct recomputation and
float32 shader arithmetic at fixed samples. No actual bone trajectory,
full contact or clinical/release assertion."""
from pathlib import Path
import numpy as np,json,hashlib,time,sys
D=Path('../grid1400');G=Path('../grid0400');O=G/'lower-morph-visual-payload';O.mkdir(exist_ok=True,parents=True);R=Path('research/20270101-0400');R0=Path('research/20270101-0330');H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();S=.00555
tags={0:'lower-lod-residual-a0-0400',30:'lower-lod-residual-a30-0330',60:'lower-lod-residual-a60-0330',90:'lower-lod-residual-a90-0330',135:'lower-lod-residual-interguard2-a135-0400',171:'lower-lod-residual-interguard2-a171-0400'}
def rd(p,typ,h):
 b=p.read_bytes();assert H(b)==h;return np.frombuffer(b,typ).reshape(-1,3)
def save(name,b):
 p=O/name;raw=b.tobytes();p.write_bytes(raw);return dict(file=name,sha256=H(raw),dtype=str(b.dtype),shape=list(b.shape))
poses={};m=dict(scope=__doc__,vertices=0,faces=0,angles=list(tags),endpoints=[],intervals=[],releaseReady=False);F0=None
for a,t in tags.items():
 P=D/(t+'-part');q=json.load(open(P/'receipt.json'));assert q['ownerFloat32Exact']and q['virtualOwnerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0
 F=rd(P/'lower-faces.bin','<u4',q['facesSHA']);hi=rd(P/'lower-hi.bin','<f4',q['highSHA']);lo=rd(P/'lower-lo.bin','<f4',q['lowSHA']);Y=hi.astype(float)+lo.astype(float);assert H(Y.tobytes())==q['decodedSHA']
 if F0 is None:F0=F;m['vertices']=len(Y);m['faces']=len(F);m['indices']=save('faces.u32',F)
 else:assert np.array_equal(F,F0) and len(Y)==m['vertices']
 poses[a]=(Y,hi,lo);m['endpoints'].append(dict(angle=a,tag=t,high=save(f'a{a}-hi.f32',hi),low=save(f'a{a}-lo.f32',lo),decodedSHA=q['decodedSHA']))
def summed(c):
 a=np.zeros((m['vertices'],3),float);np.add.at(a,F0.ravel(),np.repeat(c,3,axis=0));return a
def normal(V):
 T=V[F0];return summed(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]))
def norm(x):return x/np.maximum(np.linalg.norm(x,axis=1)[:,None],1e-300)
rows=[]
for a,b in zip(list(tags)[:-1],list(tags)[1:]):
 Y0,h0,l0=poses[a];Y1,h1,l1=poses[b];A=Y0[F0];B=Y1[F0];u=A[:,1]-A[:,0];v=A[:,2]-A[:,0];du=(B[:,1]-B[:,0])-u;dv=(B[:,2]-B[:,0])-v
 C0=summed(np.cross(u,v));C1=summed(np.cross(du,v)+np.cross(u,dv));C2=summed(np.cross(du,dv));C=[x.astype('<f4')for x in [C0,C1,C2]];entry=dict(angles=[a,b],coefficients=[save(f'a{a}-{b}-normal-c{i}.f32',x)for i,x in enumerate(C)],samples=[])
 for t in np.linspace(0,1,9):
  exact=Y0+(Y1-Y0)*t;reference=normal(exact);math=C0+t*C1+t*t*C2;assert np.max(abs(math-reference))<1e-14
  # shader-equivalent separate split high/low arithmetic; exact endpoints guarded
  tf=np.float32(t);one=np.float32(1)-tf;hp=(one*h0+tf*h1).astype('<f4');lp=(one*l0+tf*l1).astype('<f4');approx=hp.astype(float)+lp.astype(float)
  N=(C[0]+tf*(C[1]+tf*C[2])).astype('<f4');d=norm(reference);e=norm(N.astype(float));err=np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',d,e),-1,1)));ok=np.linalg.norm(reference,axis=1)>1e-20;dv0=np.linalg.norm(approx-exact,axis=1)/S
  row=dict(t=float(t),angle=float(a+(b-a)*t),maxSplitPositionMm=float(dv0.max(initial=0)),p95SplitPositionMm=float(np.quantile(dv0,.95)),normalDegMax=float(err[ok].max(initial=0)),normalDegP95=float(np.quantile(err[ok],.95)),normalNearZero=int((~ok).sum()),maxPolynomialAbsError=float(abs(math-reference).max(initial=0)))
  entry['samples'].append(row);rows.append(row)
 m['intervals'].append(entry);print(a,b,'max position mm',max(x['maxSplitPositionMm']for x in entry['samples']),'max normal deg',max(x['normalDegMax']for x in entry['samples']),flush=True)
# A genuine Float32 shader arithmetic diagnostic, not GPU raster readback.
q=dict(scope=__doc__,samples=rows,maxSplitPositionMm=max(x['maxSplitPositionMm']for x in rows),maxNormalDeg=max(x['normalDegMax']for x in rows),seconds=time.time()-ts,releaseReady=False)
m['proof']=dict(maxSplitPositionMm=q['maxSplitPositionMm'],maxNormalDeg=q['maxNormalDeg'])
expected=R/'lower-morph-payload-manifest0400.json'
if expected.exists():
 old=json.load(open(expected));assert all(m[k]==old[k]for k in ['vertices','faces','angles','indices','endpoints','releaseReady'])
 for x,y in zip(m['intervals'],old['intervals']):assert x['angles']==y['angles'] and x['coefficients']==y['coefficients']
 # Numerical aggregate diagnostics may differ by floating-point implementation;
 # immutable payload identities must agree exactly. Recomputed proof remains saved separately.
 assert q['maxSplitPositionMm']<.0001 and q['maxNormalDeg']<.001
 m=old

(O/'manifest.json').write_text(json.dumps(m,indent=2));(G/'lower-morph-polynomial-proof0400.json').write_text(json.dumps(q,indent=2));print(q['maxSplitPositionMm'],q['maxNormalDeg'])
