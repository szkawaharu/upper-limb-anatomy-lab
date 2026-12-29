"""Exact rational source-plane verification of the 2-to-3 sliver repair.
No physical source vertex is moved; exact reconstruction gives a separate
mathematical witness for the union-derived representation."""
from pathlib import Path as P
from fractions import Fraction as Q
import numpy as np,json,hashlib
O=P('test-results/v077-sliver-exact-reconstruction1430');O.mkdir(parents=True,exist_ok=True)
f=next(P('/tmp/flip').rglob('2to3-150925.npz'));H=lambda b:hashlib.sha256(b).hexdigest()
assert H(f.read_bytes())=='b87ad4cd58e1b46fa8ff339d81f45786109043e93f697d13b5c810541bd05974'
a=np.load(f);W=a['nodesMm'];T=a['elements'];orig=np.load(next(P('/tmp/cell').rglob('verifiedHolesQuality-cell-diagnostic.npz')));assert np.array_equal(W,orig['nodesMm'])
j=json.load(open(next(P('/tmp/parent').rglob('receipt.json'))));derived,raw=j['rows'];assert all(x['recoveredAll']and x['exactReconstructedTetra']['exactZero']for x in j['rows'])
E0={p['node']:tuple(Q(x)for x in p['exactRecovered'])for p in derived['points']};E1={p['node']:tuple(Q(x)for x in p['exactRecovered'])for p in raw['points']};assert E0==E1
def pt(i):return E0.get(int(i),tuple(Q(float(x))for x in W[int(i)]))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def det(t):
 a,b,c,d=map(pt,t);return dot(sub(b,a),cross(sub(c,a),sub(d,a)))
def bary(p,tri):
 a,b,c=map(pt,tri);x=sub(pt(p),a);n=cross(sub(b,a),sub(c,a));den=dot(n,n)
 b1=dot(cross(x,sub(c,a)),n)/den;b2=dot(cross(sub(b,a),x),n)/den
 return dot(x,n)==0,(1-b1-b2,b1,b2)
old=orig['elements'][orig['keepCandidate']];oldT={tuple(sorted(t))for t in old};newT={tuple(sorted(t))for t in T};removed=sorted(oldT-newT);added=sorted(newT-oldT)
assert len(removed)==2 and len(added)==3
base=[27434,27462,27507];extra=27459;apex=30254
on,bb=bary(extra,base)
oldDet=[det(t)for t in removed];newDet=[det(t)for t in added];ratio=sum(abs(x)for x in newDet)==sum(abs(x)for x in oldDet)
out={'sourceExactReconstructionSameRawAndDerived':E0==E1,'fourCoplanar':det([27507,27462,27434,27459])==0,'extraPointExactlyOnBasePlane':on,'extraPointBarycentric':[str(x)for x in bb],'extraPointStrictlyInsideBase':bool(min(bb)>0),'originalSliverMaterialVolumeZero':bool(sum(x==0 for x in oldDet)==1),'oldAbsVolumesMm3':[float(abs(x)/6)for x in oldDet],'newAbsVolumesMm3':[float(abs(x)/6)for x in newDet],'newAllExactPositiveMagnitude':all(x!=0 for x in newDet),'exactVolumePartition':bool(ratio),'oldTets':[list(map(int,t))for t in removed],'newTets':[list(map(int,t))for t in added],'maximumReconstructionFromSavedMm':max(float(np.linalg.norm(np.array([float(a)for a in x])-W[i]))for i,x in E0.items()),'releaseReady':False}
print('EXACT_SOURCE_FLIP',json.dumps(out),flush=True);(O/'receipt.json').write_text(json.dumps(out,indent=2))
