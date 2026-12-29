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
O=P('test-results/v077-union-material-flow1430');O.mkdir(parents=True,exist_ok=True)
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

# Evaluate the actual known common field on the new rest material.
# All parameters start independently from the exact same rest material;
# rejected poses are never used as a new starting point.
D=next(x.parent for x in P('/tmp/interior1430').rglob('receipt.json'));rr=json.load(open(D/'receipt.json'));p=D/'interior-quality-candidate.npz';assert H(p.read_bytes())==rr['candidateSha'];q=np.load(p);W=q['nodesMm'];EL=q['elements'];src=q['sourceVertexIndices'];F=q['originalFaces'];pins=q['originalPinIndices'];reg=q['region'];par=q['parentFace']
pin0=np.array([tuple(x)in {tuple(y)for y in zero} for x in W[pins]]) if False else None
Z0=set(map(tuple,zero));Z1=set(map(tuple,one));p0=np.array([tuple(x)in Z0 for x in W[pins]]);p1=np.array([tuple(x)in Z1 for x in W[pins]]);assert (p0^p1).all()
P0idx=pins[p0];P1idx=pins[p1];assert len(P0idx)+len(P1idx)==3194
isFree=np.ones(len(W),bool);isFree[pins]=False
# Additional boundary subdivision nodes remain bound to the unchanged source
# edges. One edge is hard fixed; all four are explicit numerical constraints.
from fractions import Fraction as Q
bindings=[(30615,4675,5789,Q('1268521591018040/1486295988253079')),(30616,4975,6131,Q('567671871710051/635957418131456')),(30617,17859,17894,Q('107308806732731/140737488355328')),(30618,28215,28675,Q('16832627178719/32271681401347'))]
for j,a,b,t in bindings:
 x=np.array([float(Q(float(W[a,k]))*(1-t)+Q(float(W[b,k]))*t)for k in range(3)]);assert norm(x-W[j])<1e-10
def tensor(X):
 A=X[EL];return np.stack([A[:,k]-A[:,0]for k in [1,2,3]],axis=2)
d0=np.linalg.det(tensor(W));assert (abs(d0)/6>1e-12).all()
# Invariant conditioning for the diagnostic rest material.
A0=W[np.sort(EL,axis=1)];condition=[]
for j in range(4):
 mm=np.stack([A0[:,k]-A0[:,j]for k in range(4)if k!=j],axis=2);condition.append(np.linalg.cond(mm))
condition=np.max(condition,axis=0)
print('UNION_MATERIAL_REFERENCE',json.dumps({'nodes':len(W),'elements':len(EL),'fixedOrigin':len(P0idx),'fixedInsertion':len(P1idx),'restMinVolumeMm3':float((abs(d0)/6).min()),'conditionAbove1e4':int((condition>1e4).sum())}),flush=True)
def advance(alpha,n):
 X=W.copy();U=W[isFree].copy();dt=alpha/n
 for j in range(n):
  t=j*dt;k1=Fvel(U,t,20.,1.);k2=Fvel(U+k1*dt/2,t+dt/2,20.,1.);k3=Fvel(U+k2*dt/2,t+dt/2,20.,1.);k4=Fvel(U+k3*dt,t+dt,20.,1.);U+=dt*(k1+2*k2+2*k3+k4)/6
 X[isFree]=U;X[P0idx]=W[P0idx];X[P1idx]=rigid(W[P1idx],alpha)
 return X
def bind(X):
 X=X.copy()
 for j,a,b,t in bindings:X[j]=X[a]*(1-float(t))+X[b]*float(t)
 return X
def measure(X,alpha):
 J=np.linalg.det(tensor(X))/d0;n=J<=0;b=(J<.5)|(J>2);wt=abs(d0)/6
 assert np.array_equal(X[P0idx],W[P0idx])and np.array_equal(X[P1idx],rigid(W[P1idx],alpha))
 return {'nonpositive':int(n.sum()),'bandOut':int(b.sum()),'negativeRestVolumeMm3':float(wt[n].sum()),'bandOutRestVolumeMm3':float(wt[b].sum()),'minJ':float(J.min()),'maxJ':float(J.max()),'totalVolumeRatio':float(wt@J/wt.sum()),'negativeHighCondition':int((n&(condition>1e4)).sum()),'negativeOrdinaryCondition':int((n&(condition<=1e4)).sum()),'negativeAllSourceBoundary':int((n&np.isin(EL,src).all(1)).sum()),'exactFixed':True}
out=[]
for alpha,n in [(.000625,4),(.02,12),(.12,24),(1.,32)]:
 X0=advance(alpha,n);X=advance(alpha,2*n);direct=measure(X,alpha);Y=bind(X);bound=measure(Y,alpha)
 delta=norm(X-X0);d=norm(Y-X)
 row={'parameter':alpha,'steps':[n,2*n],'maxIntegrationDifferenceMm':float(delta.max()),'p95IntegrationDifferenceMm':float(np.quantile(delta,.95)),'virtualEdgeMaxCorrectionMm':float(d.max()),'continuousNodeField':direct,'edgeBoundField':bound}
 f=O/('union-material-parameter-'+str(alpha)+'.npz');np.savez_compressed(f,positionsMm=Y,continuumNodePositionsMm=X,sourceMm=W,elements=EL,sourceVertexIndices=src,originalFaces=F,region=reg,parentFace=par,pins=pins);row['sha256']=H(f.read_bytes());out.append(row)
 print('UNION_MATERIAL_FLOW',json.dumps(row),flush=True);(O/'receipt.json').write_text(json.dumps({'scope':'Independent static numerical common-field diagnostic on new material. Parameter is not actual joint angle except endpoint where the field uses prior real shoulder transform. Not accepted.','rows':out,'releaseReady':False},indent=2))
