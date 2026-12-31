"""Measured midpoint interpolation factorization at source child vertices.
Eight scalar basis fields plus sparse grid residual; source locations
and endpoint split fields unchanged. Numerical CPU/storage experiment,
not actual rendering, continuous path or mobile benchmark."""
from pathlib import Path
import numpy as np, json,hashlib,time
# Reuse independently checked harmonic basis.
s0=Path('research/20270101-0030/owner-affine-basis0030.py').read_text()
exec(compile(s0,'checked-affine-basis','exec'))
# The affine correction coefficient at this actual midpoint:
coef=[]
for key,ix in zip(['scapula','humerus'],pin):
 R0,p0=aff(rig[134.5][key]);R1,p1=aff(rig[135][key]);Ra,pa=aff(rig[134.75][key]);dr=Ra-.5*R0-.5*R1;dt=pa-.5*p0-.5*p1;coef.append(np.vstack([dr@c+dt,(dr*scale[None,:]).T]))
coef=np.vstack(coef);final='midpoint-group-opt0030';opt=np.load(D/(final+'.npz'));initial=np.load(D/'midpoint134p75-harmonic0030.npz');delta=opt['field']-initial['field'];support=(delta!=0).any(1)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
def find(t,k):
 P=D/(t+'-parts');r=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']==k)
 def rd(name,typ,h,dim=3):d=(P/f'{k}-{name}.bin').read_bytes();assert H(d)==r[h];return np.frombuffer(d,typ).reshape(-1,dim)
 return rd('source-mm','<f8','sourceMmSHA'),rd('decoded','<f8','decodedSHA'),rd('hi','<f4','highSHA'),rd('lo','<f4','lowSHA'),rd('faces','<u4','facesSHA'),np.fromfile(P/f'{k}-owner.bin','<i8')
rows=[]
for k in ['v60DeltMid','v60DeltPost']:
 X0,A,_,_,F,C=find(aTag,k);X1,Z,_,_,F1,C1=find(bTag,k);X2,Q,hi,lo,F2,C2=find(final,k);assert np.array_equal(X0,X1)and np.array_equal(X0,X2)and np.array_equal(F,F1)and np.array_equal(F,F2)and np.array_equal(C,C2)
 J,W=weights(X0,opt['lo'],opt['n'],float(opt['step']));bv=np.einsum('ij,ijk->ik',W,B[J]);rv=np.einsum('ij,ijk->ik',W,delta[J]);b32=bv.astype('<f4');r32=rv.astype('<f4');endpoint=(A+Z)*.5
 def evaluate():return endpoint+(b32.astype(float)@coef+r32.astype(float))*S
 predicted=endpoint+(bv@coef+rv)*S;v=evaluate();elapsed=[]
 for i in range(4):
  t=time.perf_counter();v=evaluate();h0=v.astype('<f4');l0=(v-h0.astype(float)).astype('<f4');elapsed.append(1000*(time.perf_counter()-t))
 # Owner pinned source vertices map through exact true rigid support at sampled midpoint. 
 assert len(C)==len(C1)==len(C2) and np.isin(C,[0,1,3]).all()
 own=np.flatnonzero(C!=0)
 out=dict(muscle=k,vertices=len(v),faces=len(F),basisFloat32Bytes=b32.nbytes,humerusOnlyFloat32Bytes=b32[:,4:].nbytes,sparseGridResidualNodes=int(support.sum()),affectedSourceVertices=int((support[J]&(W>1e-12)).any(1).sum()),residualDenseFloat32Bytes=r32.nbytes,pred64MaxPositionErrorMm=float(np.max(np.linalg.norm(predicted-Q,axis=1))/S),pred32BasisMaxPositionErrorMm=float(np.max(np.linalg.norm(v-Q,axis=1))/S),sourceOwners=len(own),ownerRoundedHighEqual=bool(np.array_equal(h0[own],hi[own])),highMismatchedVertices=int((h0!=hi).any(1).sum()),lowMismatchedVertices=int((l0!=lo).any(1).sum()),cloudCpuInterpolationAndSplitPackMs=[float(x)for x in elapsed]);print(out,flush=True);rows.append(out)
(G/'owner-vertex-factorization0030.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
