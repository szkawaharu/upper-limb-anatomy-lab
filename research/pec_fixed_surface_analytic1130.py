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
R=P('/tmp/v077-1100/modules');G=P('/tmp/v077-1030/gap');A=P('/tmp/v077-1030/pec')
O=P('/tmp/v077-1130/surface-analytic-audit');O.mkdir(parents=True,exist_ok=True)
r=json.load(open(G/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def read(it,dt='<f4'):
 b=(G/it['path']).read_bytes();assert H(b)==it['sha'];return np.frombuffer(b,dt).copy()
def norm(x):return np.linalg.norm(x,axis=-1)
body={};raw={}
for row in fr['pose']['targetRows']:
 id=row['id'];V=read(row['rest']).reshape(-1,3).astype(float)/s;Y=read(row['positions']).reshape(-1,3).astype(float)/s;F=read(row['faces'],'<u4').reshape(-1,3).astype(int);w=read(row['weights']).astype(float)
 body[id]={'V':V,'Y':Y,'F':F,'w':w,'p0':w==0,'p1':w==1}
 if id not in ['v60PecStern','v60PecAbd']:continue
 q=np.load(A/id/'source-raw-and-lift.npz');M=q['sourceToCommon'];assert np.array_equal(q['weights'],w[M])
 raw[id]={'V':q['positionsMm'],'F':q['faces'].astype(int),'w':q['weights'],'p0':q['rawFixed0'],'p1':q['rawFixed1']}
names=['v60PecStern','v60PecAbd'];sets=[body[k] for k in names]+[raw[k] for k in names]
zero=np.concatenate([z['V'][z['p0']]for z in sets]);one=np.concatenate([z['V'][z['p1']]for z in sets]);assert len(zero)>0 and len(one)>0
zero=np.unique(zero,axis=0);one=np.unique(one,axis=0)
soft=np.unique(np.concatenate([z['V'][(z['w']<.065)&~z['p0']]for z in sets]),axis=0);assert len(soft)>0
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

from fixed_support1130 import support_primitives,Support,edges as surface_edges
P0,K0,stats0,samples0=support_primitives(sets,'p0');P1,K1,stats1,samples1=support_primitives(sets,'p1')
S0=Support(P0,K0);S1=Support(P1,K1)
rng=np.random.default_rng(1130);bb=np.vstack([zero,one]);bounds=(bb.min(0)-15,bb.max(0)+15);probes=rng.uniform(*bounds,size=(1000,3))
# Independently confirm exact nearest support distance with VTK and all original
# vertices, fixed edges' midpoints and fixed triangular face centroids.
checks=[]
for S,ss,ps in [(S0,samples0,P0),(S1,samples1,P1)]:
 probes0=np.concatenate([probes,ps[rng.choice(len(ps),min(500,len(ps)),replace=False)].mean(1)])
 chk=S.vtk_check(probes0);chk['selfSupportMaxMm']=max((float(S.query(a).max())for s0 in ss for a in s0.values()if len(a)),default=0.);assert chk['maxErrorMm']<1e-8 and chk['selfSupportMaxMm']<1e-8;checks.append(chk)
speed=norm(np.cross(rv,one)+v).max();maxDiameter=float(norm(P1[:,None]-P1[:,:,None]).max())
tt=np.linspace(0,1,129);sep=np.array([S0.query(rigid(one,t)).min()for t in tt]);sepLower=float(sep.min()-maxDiameter-speed/256);assert sepLower>0
rec0={'originSupportPrimitiveCounts':[int((K0==i).sum())for i in [1,2,3]],'insertionSupportPrimitiveCounts':[int((K1==i).sum())for i in [1,2,3]],'originalSetsOrigin':stats0,'originalSetsInsertion':stats1,'independentDistanceChecks':checks,'maxInsertionPrimitiveDiameterMm':maxDiameter,'sampledMinVertexToOriginSupportMm':float(sep.min()),'continuousConservativeLowerBoundMm':sepLower,'thetaDeg':float(np.degrees(theta))}
print('SURFACE_SUPPORT',json.dumps(rec0),flush=True)
def Fvel(x,t,p,gamma,softOn,style='power',old=False):
 Q,z=T(t);xr=Q.inv().apply(x-z)
 if old:d0=tree0.query(x)[0];d1=tree1.query(xr)[0]
 else:d0=S0.query(x);d1=S1.query(xr)
 if softOn:d0=np.minimum(d0,np.hypot(softTree.query(x)[0],8.))
 d0p=d0**p;d1p=d1**p;w=d0p/np.maximum(d0p+d1p,1e-30)
 if style=='smooth':w=w*w*(3-2*w)
 w=w**gamma
 return w[:,None]*(np.cross(rv,x)+v)
def integrate(V,n,p,gamma,softOn,style='power',old=False,progress=False):
 U=V.copy();dt=1./n
 for j in range(n):
  t=j*dt;k1=Fvel(U,t,p,gamma,softOn,style,old);k2=Fvel(U+dt*.5*k1,t+.5*dt,p,gamma,softOn,style,old);k3=Fvel(U+dt*.5*k2,t+.5*dt,p,gamma,softOn,style,old);k4=Fvel(U+dt*k3,t+dt,p,gamma,softOn,style,old)
  U+=dt*(k1+2*k2+2*k3+k4)/6
  if progress and j%32==31:print('INTEGRATE',n,j+1,time.monotonic(),flush=True)
 return U

# Evaluate the unmodified analytic velocity at all actual fixed surface vertices,
# all surface edge midpoints and face centroids (not tetra interior chords).
rows=[]
for name,p,g,soft,style in [('surfaceSmooth',1.,1.,True,'smooth'),('surface1soft2',1.,2.,True,'power')]:
 for label,ss,group in [('origin',samples0,0),('insertion',samples1,1)]:
  for i,r in enumerate(ss):
   for kind,X in r.items():
    if not len(X):continue
    maxErr=0.;times=np.linspace(0,1,9)
    for t in times:
     Z=rigid(X,t)if group else X;vel=Fvel(Z,t,p,g,soft,style);exact=np.cross(rv,Z)+v if group else np.zeros_like(Z)
     maxErr=max(maxErr,float(norm(vel-exact).max()))
    rows.append({'name':name,'attachment':label,'set':i,'feature':kind,'samples':len(X),'timeSamples':len(times),'maxVelocityErrorMmPerParameter':maxErr})
 print(name,'maximum',max(r['maxVelocityErrorMmPerParameter']for r in rows if r['name']==name),flush=True)
(O/'receipt.json').write_text(json.dumps({'support':rec0,'analyticVelocityAudit':rows,'releaseReady':False},indent=2))
