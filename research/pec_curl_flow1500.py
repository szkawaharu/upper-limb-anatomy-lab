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
O=P('test-results/v077-pec-curl-flow1500');O.mkdir(parents=True,exist_ok=True)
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

from fixed_support1130 import Support,support_primitives
P0,K0,st0,_=support_primitives(sets,'p0');P1,K1,st1,_=support_primitives(sets,'p1');S0=Support(P0,K0);S1=Support(P1,K1)
# Clavicular origin is not fixed (no original zero-weight vertex). The nearby
# existing low weights and exact source clavicle surface enter as soft guidance only.
softC=np.unique(np.concatenate([z['V'][z['w']<.14]for k,z in enumerate(sets)if k%3==2]),axis=0);tc=cKDTree(softC)
f=P('/tmp/clavbone1130.stl');b=f.read_bytes();assert H(b)=='f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'
n=int.from_bytes(b[80:84],'little');assert len(b)==84+50*n
dt=np.dtype([('normal','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);rawT=np.frombuffer(b[84:],dt)['v'].reshape(-1,3).astype(float);clavT=np.c_[-(rawT[:,0]+14),1.70/s+rawT[:,2]-1341,rawT[:,1]+72+.08/s].reshape(-1,3,3);SC=Support(clavT,np.full(len(clavT),3))
def screw(z):
 Q=Rotation.from_quat(z['q']);rv=Q.as_rotvec();th=norm(rv);om=np.array([[0,-rv[2],rv[1]],[rv[2],0,-rv[0]],[-rv[1],rv[0],0]]);om2=om@om
 def J(t):return t*np.eye(3)+(1-np.cos(t*th))/th**2*om+(t*th-np.sin(t*th))/th**3*om2
 p=np.array(z['p'])/s-Q.apply(np.array(z['rest'])/s);v=np.linalg.solve(J(1.),p)
 return rv,v,lambda t:(Rotation.from_rotvec(rv*t),J(t)@v)
cv,ct,TC=screw(fr['prep']['bones']['clavicle'])
def smooth(x):
 x=np.clip(x,0,1);return x*x*(3-2*x)
def Fvel(x,t,sigma,strength):
 Q,z=T(t);C,c=TC(t);d0=S0.query(x);d1=S1.query(Q.inv().apply(x-z));dcx=C.inv().apply(x-c)
 dc=np.minimum(tc.query(dcx)[0],SC.query(dcx)+4.)
 ds=np.minimum(d0,np.hypot(softTree.query(x)[0],8.));h=smooth(ds/np.maximum(ds+d1,1e-30))
 g=smooth(d0/6.)*smooth(d1/6.);wc=strength*g*np.exp(-.5*(dc/sigma)**2)
 return ((1-wc)*h)[:,None]*(np.cross(rv,x)+v)+wc[:,None]*(np.cross(cv,x)+ct)
def integrate(V,n,sigma,strength):
 X=V.copy();dt=1/n
 for j in range(n):
  t=j*dt;k1=Fvel(X,t,sigma,strength);k2=Fvel(X+k1*dt/2,t+dt/2,sigma,strength);k3=Fvel(X+k2*dt/2,t+dt/2,sigma,strength);k4=Fvel(X+k3*dt,t+dt,sigma,strength);X+=dt*(k1+2*k2+2*k3+k4)/6
  if (j+1)%8==0:print('THREE_PROGRESS',n,j+1,flush=True)
 return X

# Diagnostic volumetric alternative: rigid screws are divergence-free. For a
# spatial weight w and vector potential A, curl(w A)=w curl(A)+grad(w)×A.
# Preserve the original attachment support where weights and their gradients
# are exactly constant. Nearest-distance medial-axis nonsmoothness and finite
# differences mean this is a numerical candidate, NOT a certified solenoidal field.
def weight(x,t):
 Q,z=T(t);C,c=TC(t);d0=S0.query(x);d1=S1.query(Q.inv().apply(x-z));dcx=C.inv().apply(x-c)
 dc=np.minimum(tc.query(dcx)[0],SC.query(dcx)+4.)
 ds=np.minimum(d0,np.hypot(softTree.query(x)[0],8.))
 h=smooth(ds/np.maximum(ds+d1,1e-30));g=smooth(d0/6.)*smooth(d1/6.);wc=g*np.exp(-.5*(dc/20.)**2)
 return np.c_[(1-wc)*h,wc],d0,d1
def potentials(x,t):
 Q,z=T(t);C,c=TC(t);ch=(zero.mean(0)+Q.apply(one.mean(0))+z)/2;cc=C.apply(softC.mean(0))+c
 r=x-ch;p=x-cc
 uh=np.cross(rv,ch)+v;uc=np.cross(cv,cc)+ct
 return .5*np.cross(uh,r)-.5*(r*r).sum(1)[:,None]*rv,.5*np.cross(uc,p)-.5*(p*p).sum(1)[:,None]*cv
def curl_velocity(x,t,lam,h=.005):
 weights,d0,d1=weight(x,t)
 orig0=d0<1e-10;orig1=d1<1e-10;assert not (orig0&orig1).any()
 weights[orig0]=0;weights[orig1]=[1,0]
 # Centered differentiation: all source hard feature gradients vanish
 # analytically for the smooth endpoint weights; no new hard support points.
 grad=np.empty((len(x),2,3))
 for k in range(3):
  d=np.eye(3)[k]*h;grad[:,:,k]=(weight(x+d,t)[0]-weight(x-d,t)[0])/(2*h)
 grad[orig0|orig1]=0
 A,B=potentials(x,t);base=weights[:,0,None]*(np.cross(rv,x)+v)+weights[:,1,None]*(np.cross(cv,x)+ct)
 corr=np.cross(grad[:,0,:],A)+np.cross(grad[:,1,:],B)
 return base+lam*corr
# Use the same exact numeric test material and previously failed samples.
D=next(x.parent for x in P('/tmp/flow1500').rglob('receipt.json'));re=json.load(open(D/'receipt.json'))
def get(alpha):
 row=next(x for x in re['rows']if x['parameter']==alpha);file=D/('union-material-parameter-'+str(alpha)+'.npz');assert H(file.read_bytes())==row['sha256'];return np.load(file)
z=get(1.);W=z['sourceMm'];EL=z['elements'];X=z['continuumNodePositionsMm']
def de(P):
 A=P[EL];return np.linalg.det(np.stack([A[:,k]-A[:,0]for k in [1,2,3]],axis=2))
d0=de(W);Jv=de(X)/d0;neg=np.flatnonzero(Jv<=0);rng=np.random.default_rng(1500)
ids=np.unique(np.r_[neg[np.argsort(Jv[neg])[:8]],neg[np.argsort(abs(d0[neg]))[-8:]],rng.choice(neg,12,replace=False)]).astype(int)
bary=np.vstack([np.full(4,.25),.15+.4*np.eye(4)])
P0=np.einsum('ij,njk->nik',bary,W[EL[ids]]).reshape(-1,3)
# Independent samples of actual original hard points and face centers.
def anchors(S):
 x=np.unique(np.r_[S.P.reshape(-1,3),S.P.mean(1)],axis=0);return x[rng.choice(len(x),min(1000,len(x)),replace=False)]
a0=anchors(S0);a1=anchors(S1)
hard=[]
for t in [0.,.5,1.]:
 for key,P,ref in [('origin',a0,np.zeros_like(a0)),('insertion',rigid(a1,t),np.cross(rv,rigid(a1,t))+v)]:
  c=curl_velocity(P,t,1.);hard.append({'time':t,'group':key,'samples':len(P),'maxVelocityErrorMm':float(norm(c-ref).max())})
print('CURL_HARD_SUPPORT',json.dumps(hard),flush=True)
def integrate_to(U,alpha,n,lam,h):
 Y=U.copy();dt=alpha/n
 for j in range(n):
  t=j*dt
  def fun(X,t):
   return Fvel(X,t,20.,1.) if lam==0 else curl_velocity(X,t,lam,h)
  k1=fun(Y,t);k2=fun(Y+k1*dt/2,t+dt/2);k3=fun(Y+k2*dt/2,t+dt/2);k4=fun(Y+k3*dt,t+dt);Y+=dt*(k1+2*k2+2*k3+k4)/6
 return Y
# Compare full endpoint deformation of the same sampled material points, not
# a surrogate rig. Numerical derivatives of each continuous map.
rows=[]
for lam in [0.,.25,.5,1.]:
 alpha=1.;h=.012;n=40
 U=np.vstack([P0]+[P0+np.eye(3)[k]*h for k in range(3)]+[P0-np.eye(3)[k]*h for k in range(3)])
 Z=integrate_to(U,alpha,n,lam,.004).reshape(7,len(P0),3)
 mat=np.stack([(Z[1+k]-Z[4+k])/(2*h)for k in range(3)],axis=2);detv=np.linalg.det(mat).reshape(len(ids),5)
 if lam==0:baseline=Z[0].copy()
 delta=norm(Z[0]-baseline)
 row={'correction':lam,'samples':len(P0),'linearNegativeCellsSampled':len(ids),'allFivePositive':int((detv>0).all(1).sum()),'allFiveBand':int(((detv>=.5)&(detv<=2)).all(1).sum()),'minJ':float(detv.min()),'maxJ':float(detv.max()),'maxMoveFromOrdinaryFieldMm':float(delta.max()),'medianMoveFromOrdinaryFieldMm':float(np.median(delta))}
 rows.append(row);print('CURL_CONTINUUM_RESULT',json.dumps(row),flush=True)
 (O/'receipt.json').write_text(json.dumps({'scope':'Point-sampled continuous map, finite gradient curl correction, not clinical or shape acceptance','hard':hard,'rows':rows,'releaseReady':False},indent=2))
