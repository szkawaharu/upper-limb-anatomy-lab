"""Research-only common spatial flow for source stern/abdominal pectoralis.
A single Lipschitz velocity field moves both meshes with their exact existing pin
sets. Numerical integration and piecewise-linear triangles still require all
shape/contact/local-volume checks, and source rest overlaps are NOT accepted.
"""
from pathlib import Path as P
import numpy as np,json,hashlib,re,time,collections
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.linalg import solve
R=P('research');G=P('/tmp/gap1130');G=next(x.parent for x in G.rglob('receipt.json'));A=P('/tmp/pecraw1130');A=next(x.parent for x in A.rglob('receipt.json'))
O=P('test-results/v077-screw-invariant1500');O.mkdir(parents=True,exist_ok=True)
r=json.load(open(G/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def read(it,dt='<f4'):
 b=(G/it['path']).read_bytes();assert H(b)==it['sha'];return np.frombuffer(b,dt).copy()
def norm(x):return np.linalg.norm(x,axis=-1)
body={};raw={}
for row in fr['pose']['targetRows']:
 id=row['id'];V=read(row['rest']).reshape(-1,3).astype(float)/s;Y=read(row['positions']).reshape(-1,3).astype(float)/s;F=read(row['faces'],'<u4').reshape(-1,3).astype(int);w=read(row['weights']).astype(float)
 body[id]={'V':V,'Y':Y,'F':F,'w':w,'p0':w==0,'p1':w==1}
 if id not in ['v60PecStern','v60PecAbd','v60PecClav']:continue
 q=np.load(A/id/'source-raw-and-lift.npz');M=q['sourceToCommon'];assert np.array_equal(q['weights'],w[M])
 raw[id]={'V':q['positionsMm'],'F':q['faces'].astype(int),'w':q['weights'],'p0':q['rawFixed0'],'p1':q['rawFixed1']}
names=['v60PecStern','v60PecAbd','v60PecClav'];sets=[body[k] for k in names]+[raw[k] for k in names]
zero=np.concatenate([z['V'][z['p0']]for z in sets]);one=np.concatenate([z['V'][z['p1']]for z in sets]);assert len(zero)>0 and len(one)>0
zero=np.unique(zero,axis=0);one=np.unique(one,axis=0)
soft=np.unique(np.concatenate([z['V'][(z['w']<.065)&~z['p0']]for k,z in enumerate(sets)if k%3!=2]),axis=0);assert len(soft)>0
tree0=cKDTree(zero);tree1=cKDTree(one);softTree=cKDTree(soft)
qH=fr['prep']['bones']['humerus'];R1=Rotation.from_quat(qH['q']);rv=R1.as_rotvec();theta=float(norm(rv));assert theta>1e-6 and theta<np.pi
omega=np.array([[0,-rv[2],rv[1]],[rv[2],0,-rv[0]],[-rv[1],rv[0],0]])
I3=np.eye(3);om2=omega@omega
def J(t):return t*I3+(1-np.cos(t*theta))/theta**2*omega+(t*theta-np.sin(t*theta))/theta**3*om2
translation=np.array(qH['p'])/s-R1.apply(np.array(qH['rest'])/s);v=np.linalg.solve(J(1.),translation)
def T(t):
 Q=Rotation.from_rotvec(rv*t);z=J(t)@v;return Q,z
def rigid(x,t):
 Q,z=T(t);return Q.apply(x)+z
assert np.max(abs(rigid(one,1)- (R1.apply(one-np.array(qH['rest'])/s)+np.array(qH['p'])/s)))<1e-9


# For a single rigid screw u=omega×x+v, a coefficient w fixed along each
# screw orbit gives div(wu)=grad(w)·u=0. Before using that approach, test
# whether the actual hard supports can be separated in orbit coordinates.
# A sampled near-collision is diagnostic, not mathematical impossibility.
from fixed_support1130 import support_primitives,Support
P0,K0,st0,_=support_primitives(sets,'p0');P1,K1,st1,_=support_primitives(sets,'p1')
axis=rv/theta;pitch=float(np.dot(rv,v)/(theta*theta));center=np.cross(rv,v)/(theta*theta)
e=np.array([1.,0,0]);e=e-axis*np.dot(axis,e)
if norm(e)<.1:e=np.array([0.,1,0]);e=e-axis*np.dot(axis,e)
e=e/norm(e);f=np.cross(axis,e)
def cyl(x):
 d=x-center;xx=d@e;yy=d@f;return np.hypot(xx,yy),np.arctan2(yy,xx),d@axis
def features(x,cut=None,periodic=False):
 r,a,z=cyl(x)
 if periodic:
  if abs(pitch)<1e-10:return np.c_[r,z]
  ph=z/pitch-a;return np.c_[r,abs(pitch)*np.cos(ph),abs(pitch)*np.sin(ph)]
 a=np.mod(a-cut,2*np.pi)+cut
 return np.c_[r,z-pitch*a]
# Include fixed original vertex, edge midpoint and face quadrature, retaining
# all actual source primitives; no new fixed assumptions.
def samples(P,K):
 blocks=[]
 for k,p in zip(K,P):
  if k==1:blocks.append(p[:1])
  elif k==2:blocks.append(np.array([p[0]*(1-t)+p[1]*t for t in np.linspace(0,1,5)]))
  else:
   b=np.array([(i,j,4-i-j)for i in range(5)for j in range(5-i)],float)/4
   blocks.append(b@p)
 return np.unique(np.concatenate(blocks),axis=0)
A=samples(P0,K0);B=samples(P1,K1)
print('SCREW_ACTUAL',json.dumps({'rotationDeg':float(np.degrees(theta)),'pitchMmPerRadian':pitch,'singleFullOrbitAxialMm':float(2*np.pi*pitch),'axis':axis.tolist(),'axisCenterMm':center.tolist(),'originSamples':len(A),'insertionSamples':len(B),'minimumRadiusOriginMm':float(cyl(A)[0].min()),'minimumRadiusInsertionMm':float(cyl(B)[0].min())}),flush=True)
rows=[]
for cut in [None,*np.linspace(-np.pi,np.pi,12,endpoint=False)]:
 periodic=cut is None;fa=features(A,cut,periodic);fb=features(B,cut,periodic)
 tA=cKDTree(fa);tB=cKDTree(fb);d,ii=tA.query(fb);dA,ji=tB.query(fa);worst=int(np.argmin(d))
 # Insertion invariants must remain consistent throughout actual shoulder rigid
 # screw path; a branch crossing is measured and disqualifies that local chart.
 errs=[]
 for t in np.linspace(0,1,17):
  v0=features(rigid(B,t),cut,periodic);errs.append(float(norm(v0-fb).max()))
 row={'periodic':periodic,'cutRad':float(cut)if cut is not None else None,'minOriginInsertionFeatureDistanceMm':float(d.min()),'insertionP01DistanceMm':float(np.quantile(d,.01)),'insertionP05DistanceMm':float(np.quantile(d,.05)),'insertionBelow.1Mm':int((d<.1).sum()),'originBelow.1Mm':int((dA<.1).sum()),'invariantPathMaxErrorMm':max(errs),'closestSourceOriginMm':A[ii[worst]].tolist(),'closestSourceInsertionMm':B[worst].tolist()}
 rows.append(row);print('SCREW_FEATURE_SEPARATION',json.dumps(row),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':'Sample feasibility for a divergence-free coefficient along one actual humeral screw. Clavicle guidance not included, no field accepted.','rows':rows,'releaseReady':False},indent=2))
