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
R=P('research');G=P('/tmp/gap1100');G=next(x.parent for x in G.rglob('receipt.json'));A=P('/tmp/pecraw1100');A=next(x.parent for x in A.rglob('receipt.json'))
O=P('test-results/v077-pec-common-flow-1100');O.mkdir(parents=True,exist_ok=True)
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
# Both original raw and current common vertices move through the same space field.
Vall=np.concatenate([z['V']for z in sets]);allP0=np.concatenate([z['p0']for z in sets]);allP1=np.concatenate([z['p1']for z in sets]);offset=np.cumsum([0]+[len(z['V'])for z in sets])
def surf(z,X):
 V=z['V'];F=z['F'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 def area(P):return norm(np.cross(P[F[:,1]]-P[F[:,0]],P[F[:,2]]-P[F[:,0]]))
 ar=area(X)/np.maximum(area(V),1e-30);er=norm(X[E[:,1]]-X[E[:,0]])/np.maximum(norm(V[E[:,1]]-V[E[:,0]]),1e-30)
 def vol(P):
  P=P-P.mean(0);return float(np.einsum('ij,ij->i',P[F[:,0]],np.cross(P[F[:,1]],P[F[:,2]])).sum()/6)
 return {'areaBandOut':int(((ar<.5)|(ar>2)).sum()),'edgeBandOut':int(((er<.5)|(er>2)).sum()),'areaRatioMedian':float(np.median(ar)),'pseudoVolumeRatio':vol(X)/vol(V)}
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
def pair(A,z,B,y,self_=False):
 return enumerate_pairs(A[z['F']],B[y['F']],z['F']if self_ else None,y['F']if self_ else None,self_)
pairSpecs=[('v60PecStern','v60PecStern'),('v60PecAbd','v60PecAbd'),('v60PecStern','v60PecAbd'),('v60PecStern','v60PecClav'),('v60PecAbd','v60PecClav'),('v60PecStern','v59Lat'),('v60PecAbd','v59Lat')]
base={}
for i,j in pairSpecs:
 x,y=body[i],body[j];base[i,j]=(pair(x['V'],x,y['V'],y,i==j),pair(x['Y'],x,y['Y'],y,i==j))
rawBase={}
for i,j in [('v60PecStern','v60PecStern'),('v60PecAbd','v60PecAbd'),('v60PecStern','v60PecAbd')]:
 x,y=raw[i],raw[j];rawBase[i,j]=pair(x['V'],x,y['V'],y,i==j)
result=[]
for name,p,gamma,softOn in [('dist1',1.,1.,False),('dist1soft2',1.,2.,True),('dist2soft1',2.,1.,True),('dist2soft1p5',2.,1.5,True)]:
 t0=time.monotonic();X64=advance(Vall,64,p,gamma,softOn);X128=advance(Vall,128,p,gamma,softOn);con=norm(X64-X128);rec={'name':name,'p':p,'gamma':gamma,'softOriginProxy':softOn,'numericConvergenceMaxMm':float(con.max()),'numericConvergenceP95Mm':float(np.quantile(con,.95)),'sets':[],'pairs':[],'rawPairs':[]}
 posed={};rawPos={}
 for k,z in enumerate(sets):
  X=X128[offset[k]:offset[k+1]].copy();V=z['V'];p0=z['p0'];p1=z['p1'];err0=float(norm(X[p0]-V[p0]).max())if p0.any()else 0.;err1=float(norm(X[p1]-rigid(V[p1],1)).max())if p1.any()else 0.
  assert err0<.001 and err1<.001,(name,k,err0,err1)
  # Pin exact existing production values for common; raw pin coordinates rigid original.
  if k<2:
   X[p0|p1]=z['Y'][p0|p1];posed[names[k]]=X;arr=(X*s).astype('<f4');arr[p0|p1]=(z['Y'][p0|p1]*s).astype('<f4')
   f=O/(names[k]+'-'+name+'.f32');f.write_bytes(arr.tobytes());X=arr.astype(float)/s;posed[names[k]]=X
   pinExact=bool(np.array_equal(arr[p0|p1],(z['Y'][p0|p1]*s).astype('<f4')))
  else:
   X[p0]=V[p0];X[p1]=rigid(V[p1],1);rawPos[names[k-2]]=X;f=O/(names[k-2]+'-raw-'+name+'.npz');np.savez_compressed(f,positionsMm=X,faces=z['F']);pinExact=True
  row={'id':names[k%2],'raw':k>=2,'flowPinError0Mm':err0,'flowPinError1Mm':err1,'pinsExact':pinExact,'file':f.name,'sha256':H(f.read_bytes()),**surf(z,X)};rec['sets'].append(row)
 for i,j in pairSpecs:
  x,y=body[i],body[j];A0=posed.get(i,x['Y']);B0=posed.get(j,y['Y']);source,stock=base[i,j];new=pair(A0,x,B0,y,i==j)
  row={'pair':[i,j],'source':len(source[0]),'stock':len(stock[0]),'candidate':len(new[0]),'newVsSource':len(new[0]-source[0]),'newVsStock':len(new[0]-stock[0]),'newUnresolvedVsSource':len(new[1]-source[1]),'newUnresolvedVsStock':len(new[1]-stock[1])};rec['pairs'].append(row)
 for (i,j),source in rawBase.items():
  x,y=raw[i],raw[j];new=pair(rawPos[i],x,rawPos[j],y,i==j);rec['rawPairs'].append({'pair':[i,j],'source':len(source[0]),'candidate':len(new[0]),'newVsSource':len(new[0]-source[0]),'newUnresolvedVsSource':len(new[1]-source[1])})
 rec['seconds']=time.monotonic()-t0;result.append(rec);print('FLOW_RESULT',json.dumps(rec),flush=True);(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'supportLowerBoundMm':sepLower,'rows':result,'releaseReady':False},indent=2))
