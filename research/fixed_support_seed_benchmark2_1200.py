"""Exact nearest support cache candidate, original body source benchmark.
A seed is only a valid upper bound; complete BVH traversal still certifies
nearest distance. No approximation, no application changes."""
from pathlib import Path as P
import numpy as np,json,hashlib,ctypes,time
from scipy.spatial.transform import Rotation
from fixed_support1130 import Support,support_primitives
R=P('research');O=P('test-results/v077-support-cache2-1200');O.mkdir(parents=True,exist_ok=True)
G=next(x.parent for x in P('/tmp/gap1200').rglob('receipt.json'));A=next(x.parent for x in P('/tmp/raw1200').rglob('receipt.json'));C=next(x.parent for x in P('/tmp/three1200').rglob('receipt.json'))
r=json.load(open(G/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');cand=json.load(open(C/'receipt.json'))['rows'][0];s=.00555
H=lambda b:hashlib.sha256(b).hexdigest()
sets=[];source=[];target=[]
for row in fr['pose']['targetRows']:
 k=row['id']
 if k not in ['v60PecStern','v60PecAbd','v60PecClav']:continue
 def read(z,dt):b=(G/z['path']).read_bytes();assert H(b)==z['sha'];return np.frombuffer(b,dt)
 V=read(row['rest'],'<f4').reshape(-1,3).astype(float)/s;w=read(row['weights'],'<f4');F=read(row['faces'],'<u4').reshape(-1,3).astype(int)
 z=next(x for x in cand['sets']if x['id']==k and not x['raw']);b=(C/z['file']).read_bytes();assert H(b)==z['sha256'];Y=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s
 sets.append({'V':V,'F':F,'p0':w==0,'p1':w==1});source.append(V);target.append(Y)
 q=np.load(A/k/'source-raw-and-lift.npz');z=next(x for x in cand['sets']if x['id']==k and x['raw']);p=C/z['file'];assert H(p.read_bytes())==z['sha256'];Q=np.load(p);assert np.array_equal(Q['faces'],q['faces'])
 sets.append({'V':q['positionsMm'],'F':q['faces'],'p0':q['rawFixed0'],'p1':q['rawFixed1']});source.append(q['positionsMm']);target.append(Q['positionsMm'])
P0,K0,_,_=support_primitives(sets,'p0');P1,K1,_,_=support_primitives(sets,'p1');S0=Support(P0,K0);S1=Support(P1,K1)
L=ctypes.CDLL(str(R/'fixed_support_bvh1130.so'));D=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS');I=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
L.support_query_seed.argtypes=[ctypes.c_void_p,D,ctypes.c_int,D,I];L.support_query_seed.restype=None
X=np.concatenate(source);Y=np.concatenate(target);qH=fr['prep']['bones']['humerus'];rot=Rotation.from_quat(qH['q']);rv=rot.as_rotvec();p0=np.array(qH['rest'])/s;p1=np.array(qH['p'])/s
params=np.linspace(0,1,17)
inputs=[]
for a in params:
 Z=(1-a)*X+a*Y;Q=Rotation.from_rotvec(a*rv);p=(1-a)*p0+a*p1;inputs.append((np.ascontiguousarray(Z),np.ascontiguousarray(Q.inv().apply(Z-p)+p0)))
def original(S,z):return S.query(z)
def seeded(S,z,seed):
 out=np.empty(len(z),np.float64);L.support_query_seed(S.ptr,z,len(z),out,seed);assert np.all(seed>=0);return out
reference=[];maxdiff=0.;times=[]
# Warm-up not timed.
for S,z in zip([S0,S1],inputs[0]):original(S,z);seeded(S,z,np.full(len(z),-1,np.int32))
for tag in ['A','B','B','A']:
 seed=[np.full(len(X),-1,np.int32)for _ in range(2)];tt=[]
 for j,(z0,z1) in enumerate(inputs):
  t=time.perf_counter();a=[original(S,z)for S,z in zip([S0,S1],[z0,z1])]if tag=='A'else[seeded(S,z,e)for S,z,e in zip([S0,S1],[z0,z1],seed)];tt.append(time.perf_counter()-t)
  if len(reference)<=j:reference.append(a)
  else:
   for b,c in zip(reference[j],a):maxdiff=max(maxdiff,float(abs(b-c).max()));assert np.array_equal(b,c),maxdiff
 times.append({'mode':tag,'seconds':tt,'medianMs':float(np.median(tt)*1000),'p95Ms':float(np.quantile(tt,.95)*1000),'sumSeconds':float(sum(tt))});print('CACHE_BENCH',json.dumps(times[-1]),flush=True)
# Deliberately permute point order; cached seed remains a valid upper bound.
perm=np.random.default_rng(1200).permutation(len(X));seed=np.arange(len(X),dtype=np.int32)%len(P0)
z=inputs[-1][0][perm].copy();a=original(S0,z);b=seeded(S0,z,seed);assert np.array_equal(a,b)
out={'points':len(X),'sourceOriginPrimitives':len(P0),'sourceInsertionPrimitives':len(P1),'frames':len(inputs),'times':times,'exactAll':True,'maxErrorMm':maxdiff,'permuteOrderExact':True,'releaseReady':False};(O/'receipt.json').write_text(json.dumps(out,indent=2));print('CACHE_FINAL',json.dumps(out),flush=True)
