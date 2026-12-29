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
O=P('/tmp/v077-1100/flow-refined');O.mkdir(parents=True,exist_ok=True)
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
# A Lipschitz bound for distance between fixed sets across the numerical interpolation:
# |dmin(t)-dmin(t0)| <= max insertion speed * |t-t0|.
tt=np.linspace(0,1,129);sep=np.array([tree0.query(rigid(one,t))[0].min()for t in tt]);speed=norm(np.cross(rv,one)+v).max()
# velocity norm of rigid screw trajectory is invariant along trajectory.
sepLower=float(sep.min()-speed/256);assert sepLower>0
print('FLOW_SUPPORT',json.dumps({'originSites':len(zero),'insertionSites':len(one),'softSites':len(soft),'fixedSourceMinimumMm':float(sep[0]),'sampledMinimumMm':float(sep.min()),'continuousLowerBoundMm':sepLower,'maxInsertionSpeedMmPerNumericParameter':float(speed),'thetaDeg':float(np.degrees(theta))}),flush=True)
def Fvel(x,t,p,gamma,softOn):
 Q,z=T(t);d0=tree0.query(x)[0];d1=tree1.query(Q.inv().apply(x-z))[0]
 if softOn:d0=np.minimum(d0,np.hypot(softTree.query(x)[0],8.))
 d0p=d0**p;d1p=d1**p;w=(d0p/np.maximum(d0p+d1p,1e-30))**gamma
 return w[:,None]*(np.cross(rv,x)+v)
def advance(V,n,p,gamma,softOn):
 # Each trajectory is independent of all other integrated vertices; the
 # distance field uses exact prescribed support sites. Therefore pinned
 # trajectories are analytic, not approximated by RK stages. Integrate
 # only free vertices and evaluate the exact rigid/fixed trajectories.
 X=V.copy();f=~(allP0|allP1);U=V[f].copy();dt=1./n
 for j in range(n):
  t=j*dt;k1=Fvel(U,t,p,gamma,softOn);k2=Fvel(U+dt*.5*k1,t+.5*dt,p,gamma,softOn);k3=Fvel(U+dt*.5*k2,t+.5*dt,p,gamma,softOn);k4=Fvel(U+dt*k3,t+dt,p,gamma,softOn)
  U+=dt*(k1+2*k2+2*k3+k4)/6
 X[f]=U;X[allP0]=V[allP0];X[allP1]=rigid(V[allP1],1)
 return X

q=np.load(A/'v60PecAbd'/'component0-exact-tets.npz');W=q['nodesMm'];I=q['boundaryIndices'];E=q['elements'].astype(int);wt=q['restVolume'];p0=np.zeros(len(W),bool);p1=p0.copy();p0[I]=raw['v60PecAbd']['p0'];p1[I]=raw['v60PecAbd']['p1'];assert np.array_equal(W[I],raw['v60PecAbd']['V'])
ij=np.array([[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]);edges=np.sort(E[:,ij].reshape(-1,2),axis=1);edges,ei=np.unique(edges,axis=0,return_inverse=True);mid=ei.reshape(-1,6)+len(W);M=W[edges].mean(1);W2=np.vstack([W,M]);a,b,c,d=E.T;m01,m02,m03,m12,m13,m23=mid.T
tetras=[np.stack(x,axis=1)for x in [(a,m01,m02,m03),(b,m01,m12,m13),(c,m02,m12,m23),(d,m03,m13,m23)]]
diag=np.stack([norm(W2[m01]-W2[m23]),norm(W2[m02]-W2[m13]),norm(W2[m03]-W2[m12])],axis=1).argmin(1)
D0=np.stack([m01,m02,m03],axis=1)[np.arange(len(E)),diag];D1=np.stack([m23,m13,m12],axis=1)[np.arange(len(E)),diag]
ring=np.stack([np.stack([m02,m03,m13,m12],1),np.stack([m01,m03,m23,m12],1),np.stack([m01,m02,m23,m13],1)],1)[np.arange(len(E)),diag]
for j in range(4):tetras.append(np.stack([D0,D1,ring[:,j],ring[:,(j+1)%4]],axis=1))
T2=np.stack(tetras,axis=1).reshape(-1,4)
def det(P,T):return np.linalg.det(np.stack([P[T[:,i]]-P[T[:,0]]for i in [1,2,3]],axis=2))
d2=det(W2,T2);flip=d2<0;T2[flip]=T2[flip][:,[1,0,2,3]];d2=det(W2,T2);assert np.all(d2>0);assert np.allclose(d2.reshape(-1,8).sum(1)/6,wt,rtol=1e-7,atol=1e-12)
allP0=np.r_[p0,np.zeros(len(M),bool)];allP1=np.r_[p1,np.zeros(len(M),bool)]
midP0=p0[edges].all(1);midP1=p1[edges].all(1)
print('REFINEMENT_SETUP',json.dumps({'oldTets':len(E),'refinedTets':len(T2),'oldNodes':len(W),'newNodes':len(M),'newFixedEdgeMidpoints':int((midP0|midP1).sum())}),flush=True)
rows=json.load(open(O/'receipt.json'))['rows']
for name,p,g,softOn in [('dist1soft2',1.,2.,True)]:
 t=time.monotonic();base=np.load('/tmp/v077-1100/flow/'+f'v60PecAbd-raw-{name}.npz')['positionsMm'];B=W.copy();B[I]=base
 Y=advance(W2,128,p,g,softOn);oldErr=float(norm(Y[:len(W)]-B).max());print('OLD_FIELD',name,oldErr,flush=True);assert oldErr<1e-8
 Z=Y.copy();Z[len(W):][midP0]=M[midP0];Z[len(W):][midP1]=rigid(M[midP1],1)
 jj=det(B,E)/(6*wt);r=[]
 for tag,Q in [('fieldMidpoints',Y),('rigidFixedEdgeMidpoints',Z)]:
  jj2=det(Q,T2)/d2;neg=jj2<=0;out=(jj2<.5)|(jj2>2)
  r.append({'tag':tag,'nonpositive':int(neg.sum()),'minJ':float(jj2.min()),'bandOut':int(out.sum()),'negativeRestVolumeFrac':float(d2[neg].sum()/d2.sum()),'bandOutRestVolumeFrac':float(d2[out].sum()/d2.sum()),'parentsWithNegative':int(neg.reshape(-1,8).any(1).sum()),'parentNegativeNowAllPositive':int(((jj<=0)&~neg.reshape(-1,8).any(1)).sum()),'parentPositiveNowSomeNegative':int(((jj>0)&neg.reshape(-1,8).any(1)).sum())})
 rec={'name':name,'oldNonpositive':int((jj<=0).sum()),'oldNegativeRestVolumeFrac':float(wt[jj<=0].sum()/wt.sum()),'oldFieldExact':oldErr,'fixedMidpointDeviationMm':float(norm(Z-Y).max()),'refined':r,'seconds':time.monotonic()-t}
 rows.append(rec);print('REFINED',json.dumps(rec),flush=True);(O/'receipt.json').write_text(json.dumps({'rows':rows,'releaseReady':False},indent=2))
