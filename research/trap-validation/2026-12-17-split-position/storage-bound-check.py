"""Conservative encoding error bound over the full current certified affine test patch."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from hashlib import sha256
import runpy,json,sys,numpy as np
H=lambda p:sha256(Path(p).read_bytes()).hexdigest()
R=lambda p:json.loads(Path(p).read_text())
lib=runpy.run_path('certify-trap-2d-corner-triangles.py')
T,ed,coefs,keys,origDen=[lib[k] for k in ('T','ed','coefs','keys','den')]
source=Path('trap-2d-ring-16-certified-volume.npz')
volume=R('trap-2d-ring-16-certified-volume.json')
bones=R('trap-2d-ring-16-continuous-bones.json');surf=R('trap-2d-ring-16-continuous-surface.json')
assert H(source)==volume['fileSha256']==bones['patchSha256']==surf['shapeSha256']=='b2dcd65526c8da9b66ded107dfd2ef394eeac439d3eb854a173cd26c4d7be771'
assert bones['allBonesAcrossExpandedPatchPassed'] and surf['allSurfacePairsAcrossExpandedPatchPassed']
with np.load(source,allow_pickle=False) as p:
 X=p['points'];tri=p['simplex'];coords=p['parameter']
 assert len(tri)==62 and len(X)==49
with np.load('../../midrange-audit/visual-local/test-results/pilot/reference/cage.npz',allow_pickle=False) as q:
 c=q['centerWorld'];ms=float(q['worldUnitsPerMm'])
eps64=2.**-53;eps32=2.**-24
cpu_margin=1e-9
I=np.eye(3);ab=(I[0]+I[1])/2;bc=(I[1]+I[2])/2;ca=(I[2]+I[0])/2
child=np.stack([[I[0],ab,ca],[ab,I[1],bc],[ca,bc,I[2]],[ab,bc,ca]])
def encode_budget(p):
 # Exact continuous local position is a convex combination of the three knot vectors.
 local=np.max(np.abs(p),axis=0)*ms
 # Enclose host interpolation with exact barycentric coefficients, world conversion,
 # rebasing subtraction and CPU interpretation. This does not include shader matrix math
 # or errors in generating runtime pose coordinates/weights.
 host=16*eps64*(np.abs(c)+local+1.e-30)
 # For round-to-nearest binary32, after the first rounding the residual is at most
 # eps32*|local| plus subnormal half-step. Rounding that residual again costs eps32 times it.
 split=eps32*(eps32*(local+host)+2.**-150)+2.**-150
 return np.linalg.norm((host+split)/ms,axis=1)
def store(x):
 w=c+ms*x
 h=(w-c).astype('<f4').astype('f8')
 l=((w-c)-h).astype('<f4').astype('f8')
 return (h+l)/ms
cornerTests=[keys.index(k) for k in ((3,0,0),(0,3,0),(0,0,3))]
def prove(k):
 x=X[tri[k]];d=encode_budget(x)
 E=np.stack([ed(z) for z in x])
 edgeL=np.linalg.norm(E,axis=-1).max(axis=0)
 edgeErr=np.stack([d[T[:,0]]+d[T[:,j]] for j in (1,2,3)])
 q=edgeL+edgeErr
 # Sum the seven perturbation terms explicitly rather than subtract products,
 # avoiding cancellation in the bound for nearly equal products.
 n0,n1,n2=edgeL;e0,e1,e2=edgeErr
 detBound=e0*n1*n2+n0*e1*n2+n0*n1*e2+e0*e1*n2+e0*n1*e2+n0*e1*e2+e0*e1*e2
 ratioBound=np.nextafter(detBound/origDen,np.inf)*(1+1e-12)
 margin=cpu_margin+ratioBound
 for weights in (np.array([.5,.25,.25]),np.eye(3)[0],np.eye(3)[-1]):
  v0=np.einsum('i,ijk->jk',weights,x)
  measured=np.linalg.norm(store(v0)-v0,axis=1)
  assert np.all(measured<=d)
 z=coefs(E,origDen)
 todo=[(0,E,np.arange(len(origDen)),z)]
 loCert=np.inf;hiCert=-np.inf;unresolved=set();outside=set();boxes=0
 while todo:
  depth,shape,ids,q=todo.pop();boxes+=1
  allowance=margin[ids]
  lo=q.min(0)-allowance;hi=q.max(0)+allowance
  ok=(lo>=.95)&(hi<=1.05)
  if ok.any():loCert=min(loCert,float(lo[ok].min()));hiCert=max(hiCert,float(hi[ok].max()))
  corner=q[cornerTests]
  witness=((corner<.95-cpu_margin)|(corner>1.05+cpu_margin)).any(0)
  if witness.any():outside.update(map(int,ids[witness]))
  remain=~(ok|witness)
  if not remain.any():continue
  if depth>=7:
   unresolved.update(map(int,ids[remain]));continue
  n=ids[remain];v=shape[:,:,remain,:]
  for a in child:
   z=np.einsum('ij,jabc->iabc',a,v)
   todo.append((depth+1,z,n,coefs(z,origDen[n])))
 q=dict(triangle=k,parameters=coords[tri[k]].tolist(),maxInputVertexErrorMm=float(d.max()),maxStorageDeterminantRatioAllowance=float(ratioBound.max()),numericCpuReserve=cpu_margin,certifiedRangesAfterStorageAllowance=[loCert,hiCert],geometryWitnessOutOfBounds=len(outside),unresolvedAfterAllowance=len(unresolved-outside),testedSubtriangles=boxes,passed=not outside and not unresolved)
 print(json.dumps(q),flush=True)
 return q
with ProcessPoolExecutor(max_workers=4) as pool:
 results=list(pool.map(prove,range(len(tri))))
summary=dict(scope='Continuous local volume enclosure across the affine material triangle patch after a conservative separate high/low binary32 storage error allowance, measured against unchanged material geometry. No conclusion about shader clip arithmetic, rendering of all poses, physical devices or release.',shapeSha256=H(source),tetrahedra=len(T),triangles=len(tri),band=[.95,1.05],allContinuousSplitStorageBoundsPass=all(r['passed'] for r in results),maxStorageDeterminantRatioAllowance=max(r['maxStorageDeterminantRatioAllowance'] for r in results),lowestVerifiedVolumeRatio=min(x['certifiedRangesAfterStorageAllowance'][0] for x in results),highestVerifiedVolumeRatio=max(x['certifiedRangesAfterStorageAllowance'][1] for x in results),details=results,releaseEligible=False)
Path('trap-ring16-continuous-split-storage-volume.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps({k:v for k,v in summary.items() if k!='details'}),flush=True)
