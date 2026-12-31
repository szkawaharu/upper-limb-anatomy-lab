"""Exact dyadic/rational pairwise upper-distance necessary constraint
for a single globally 2-Lipschitz ambient common field at measured135.
Use actual decoded raw owner vertices of the two displayed trap meshes.
This does NOT rule out distinct charts, anatomical compatibility,
or source attachment identities; no owner changes."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,sys
from scipy.spatial import cKDTree
D=Path('../grid1400');G=Path('../grid0030');P=G/'endpoint-payload';S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'))
U=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);uc=np.fromfile(D/'trap/trap-owner.u8','u1');A=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);M=np.fromfile(D/'middle-canonical1430/canonical-mm.f64','<f8').reshape(-1,3);R=Path('/tmp/stock-midpoint0030');sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']=='v59TrapMiddle');w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');p=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-parent.bin','<u4');I=np.flatnonzero(uc==2);J=np.flatnonzero(w[p]==1);assert len(I)==980 and len(J)==276
def decode(k):
 r=next(r for r in m['rows']if r['kind']==k);h=(P/r['hi']).read_bytes();l=(P/r['lo']).read_bytes();assert H(h)==r['highSHA']and H(l)==r['lowSHA'];v=np.frombuffer(h,'<f4').astype(float)+np.frombuffer(l,'<f4');assert H(v.tobytes())==r['decodedSHA'];return v.reshape(-1,3)
Y=decode('v59TrapUpper');Z=decode('v59TrapMiddle');d,j=cKDTree(M[J]).query(U[I],k=8)
def umm(i):return tuple(Q(float(v))for v in U[i])
def mmm(i):
 a,b,c=map(lambda v:Q(float(v)),A[i]);return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
def dist(a,b):return sum((x-y)**2 for x,y in zip(a,b))
bad=[];near=0
for i,js in zip(I,j):
 for j0 in J[js]:
  x=umm(i);u=mmm(j0);y=tuple(Q(float(v))/S for v in Y[i]);z=tuple(Q(float(v))/S for v in Z[j0]);ds=dist(x,u);dp=dist(y,z)
  if dp>4*ds:
   bad.append(dict(upperOwnerIndex=int(i),middleOwnerIndex=int(j0),sourceSquaredMm=str(ds),posedSquaredMm=str(dp),ratio=float(dp/ds)**.5,sourceDistanceMm=float(ds)**.5,posedDistanceMm=float(dp)**.5))
out=dict(scope=__doc__,rawClavicleOwners=len(I),rawScapulaOwners=len(J),exactPairs=len(I)*8,exactUpperBoundViolations=len(bad),worst=sorted(bad,key=lambda q:q['ratio'],reverse=True)[:20],releaseReady=False);(G/'trap-owner-exact-pairs0030.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='worst'},'worst',out['worst'][0]if bad else None)
