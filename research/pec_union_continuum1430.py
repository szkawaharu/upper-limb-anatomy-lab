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
O=P('test-results/v077-union-continuum1430');O.mkdir(parents=True,exist_ok=True)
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

# Independent numerical derivatives of the continuous map, distinct from the
# straight tetra volume ratio. Select from current exact source material.
D=next(x.parent for x in P('/tmp/flow1430').rglob('receipt.json'));re=json.load(open(D/'receipt.json'));rng=np.random.default_rng(1430)
def integrate_to(U,alpha,n):
 X=U.copy();dt=alpha/n
 for j in range(n):
  t=j*dt;k1=Fvel(X,t,20.,1.);k2=Fvel(X+k1*dt/2,t+dt/2,20.,1.);k3=Fvel(X+k2*dt/2,t+dt/2,20.,1.);k4=Fvel(X+k3*dt,t+dt,20.,1.);X+=dt*(k1+2*k2+2*k3+k4)/6
 return X
out=[]
for alpha,hs,steps in [(.000625,[.01,.002],[8,16]),(.02,[.01,.002],[16,32]),(1.,[.02,.005],[48,64])]:
 row=next(x for x in re['rows']if x['parameter']==alpha);p=D/('union-material-parameter-'+str(alpha)+'.npz');assert H(p.read_bytes())==row['sha256'];z=np.load(p);W=z['sourceMm'];E=z['elements'];X=z['continuumNodePositionsMm']
 def de(P):
  a=P[E];return np.linalg.det(np.stack([a[:,k]-a[:,0]for k in [1,2,3]],axis=2))
 d0=de(W);linearJ=de(X)/d0;bad=np.flatnonzero((linearJ<.5)|(linearJ>2));neg=np.flatnonzero(linearJ<=0)
 if alpha<1:idx=bad
 else:
  a=neg[np.argsort(linearJ[neg])[:8]];b=neg[np.argsort(abs(d0[neg]))[-8:]];c=rng.choice(neg,min(12,len(neg)),replace=False);idx=np.unique(np.r_[a,b,c])
 bary=np.vstack([np.full(4,.25),.15+.4*np.eye(4)]);P0=np.einsum('ij,njk->nik',bary,W[E[idx]]).reshape(-1,3);vals=[]
 for h,n in zip(hs,steps):
  X0=np.vstack([P0+np.eye(3)[k]*h for k in range(3)]+[P0-np.eye(3)[k]*h for k in range(3)]);Y=integrate_to(X0,alpha,n);Y=Y.reshape(6,len(P0),3);mat=np.stack([(Y[k]-Y[k+3])/(2*h)for k in range(3)],axis=2);jacv=np.linalg.det(mat).reshape(len(idx),5);vals.append(jacv)
 jacv=vals[-1];row={'parameter':alpha,'linearBadTotal':len(bad),'linearNegativeTotal':len(neg),'sampledTets':len(idx),'sampledLinearNegative':int((linearJ[idx]<=0).sum()),'allFivePositive':int((jacv>0).all(1).sum()),'allFiveBand':int(((jacv>=.5)&(jacv<=2)).all(1).sum()),'minimumContinuumJ':float(jacv.min()),'maximumContinuumJ':float(jacv.max()),'maxTwoSettingChange':float(np.max(abs(vals[0]-jacv))),'sampleTets':[{'tet':int(i),'linearJ':float(linearJ[i]),'continuumJ':jacv[j].tolist(),'maximumChange':float(abs(vals[0][j]-jacv[j]).max())}for j,i in enumerate(idx)]};out.append(row)
 print('UNION_CONTINUUM_J',json.dumps(row),flush=True);(O/'receipt.json').write_text(json.dumps({'scope':'Independent point samples, not full-domain bound or release qualification','rows':out,'releaseReady':False},indent=2))
