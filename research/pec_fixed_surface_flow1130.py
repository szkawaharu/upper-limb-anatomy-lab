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
O=P('/tmp/v077-1130/fixed-surface-flow');O.mkdir(parents=True,exist_ok=True)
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
# Check genuine surface edges/face centroids without imposing exact trajectories.
# Old point-only support used a small sample to establish the actual surface defect.
samples=[]
for group,ss in enumerate([samples0,samples1]):
 for i,s0 in enumerate(ss):
  for k in ['edgeMid','faceCentroid']:
   X=s0[k];idx=rng.choice(len(X),min(96,len(X)),replace=False)if len(X)else []
   if len(idx):samples.append((group,i,k,X[idx]))
Samp=np.concatenate([r[-1]for r in samples]);masks=np.concatenate([np.full(len(r[-1]),r[0]==1,bool)for r in samples]);expected=Samp.copy();expected[masks]=rigid(Samp[masks],1)
# Midpoint/centroid points are neither explicitly pinned nor projected.
audit=json.load(open(O/'support-receipt.json'))['intrinsicSurfaceTrajectorySamples']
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
# Raw volume uses the exact original abdomen closed tetrahedra; refined edge
# midpoints are not force-pinned, so the test exercises the field itself.
q=np.load(A/'v60PecAbd'/'component0-exact-tets.npz');W=q['nodesMm'];Iabd=q['boundaryIndices'];E=q['elements'].astype(int);wt=q['restVolume'];assert np.array_equal(W[Iabd],raw['v60PecAbd']['V'])
ij=np.array([[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]);ee,ei=np.unique(np.sort(E[:,ij].reshape(-1,2),axis=1),axis=0,return_inverse=True);mid=ei.reshape(-1,6)+len(W);M=W[ee].mean(1);W2=np.vstack([W,M]);a,b,c,d=E.T;m01,m02,m03,m12,m13,m23=mid.T
tetras=[np.stack(x,axis=1)for x in [(a,m01,m02,m03),(b,m01,m12,m13),(c,m02,m12,m23),(d,m03,m13,m23)]]
diag=np.stack([norm(W2[m01]-W2[m23]),norm(W2[m02]-W2[m13]),norm(W2[m03]-W2[m12])],axis=1).argmin(1)
D0=np.stack([m01,m02,m03],axis=1)[np.arange(len(E)),diag];D1=np.stack([m23,m13,m12],axis=1)[np.arange(len(E)),diag]
ring=np.stack([np.stack([m02,m03,m13,m12],1),np.stack([m01,m03,m23,m12],1),np.stack([m01,m02,m23,m13],1)],1)[np.arange(len(E)),diag]
for j in range(4):tetras.append(np.stack([D0,D1,ring[:,j],ring[:,(j+1)%4]],axis=1))
T2=np.stack(tetras,axis=1).reshape(-1,4)
def det(P,elt):return np.linalg.det(np.stack([P[elt[:,i]]-P[elt[:,0]]for i in [1,2,3]],axis=2))
d2=det(W2,T2);flip=d2<0;T2[flip]=T2[flip][:,[1,0,2,3]];d2=det(W2,T2);assert np.all(d2>0);assert np.allclose(d2.reshape(-1,8).sum(1)/6,wt,rtol=1e-7,atol=1e-12)
rawP1=np.zeros(len(W),bool);rawP1[Iabd]=raw['v60PecAbd']['p1'];midP1=rawP1[ee].all(1)
SE=surface_edges(Iabd[raw['v60PecAbd']['F']]);se=set(map(tuple,SE.tolist()));surfaceMid=np.array([tuple(e) in se for e in ee]);trueMid=midP1&surfaceMid;interiorMid=midP1&~surfaceMid
# Include the exact original raw material and all common/raw free points in one flow.
Vall=np.concatenate([z['V']for z in sets]+[M]);offset=np.cumsum([0]+[len(z['V'])for z in sets]+[len(M)]);allP0=np.concatenate([z['p0']for z in sets]+[np.zeros(len(M),bool)]);allP1=np.concatenate([z['p1']for z in sets]+[np.zeros(len(M),bool)]);free=~(allP0|allP1)
def solvefield(n,p,g,soft,style):
 X=Vall.copy();X[free]=integrate(X[free],n,p,g,soft,style,progress=True);X[allP0]=Vall[allP0];X[allP1]=rigid(Vall[allP1],1);return X
def volstats(j,w):
 neg=j<=0;out=(j<.5)|(j>2);return {'nonpositive':int(neg.sum()),'minJ':float(j.min()),'maxJ':float(j.max()),'bandOut':int(out.sum()),'negativeRestVolumeFrac':float(w[neg].sum()/w.sum()),'bandOutRestVolumeFrac':float(w[out].sum()/w.sum()),'totalVolumeRatio':float(w@j/w.sum())}
result=[]
for name,p,gamma,softOn,style in [('surfaceSmooth',1.,1.,True,'smooth'),('surface1soft2',1.,2.,True,'power'),('surface1',1.,1.,False,'power')]:
 t0=time.monotonic();X64=solvefield(64,p,gamma,softOn,style);X128=solvefield(128,p,gamma,softOn,style);con=norm(X64-X128);rec={'name':name,'p':p,'gamma':gamma,'softOriginProxy':softOn,'style':style,'numericConvergenceMaxMm':float(con.max()),'numericConvergenceP95Mm':float(np.quantile(con,.95)),'sets':[],'pairs':[],'rawPairs':[]}
 posed={};rawPos={}
 for k,z in enumerate(sets):
  X=X128[offset[k]:offset[k+1]].copy();V=z['V'];p0=z['p0'];p1=z['p1'];err0=float(norm(X[p0]-V[p0]).max())if p0.any()else 0.;err1=float(norm(X[p1]-rigid(V[p1],1)).max())if p1.any()else 0.
  assert err0<1e-8 and err1<1e-8
  if k<2:
   X[p0|p1]=z['Y'][p0|p1];arr=(X*s).astype('<f4');arr[p0|p1]=(z['Y'][p0|p1]*s).astype('<f4')
   f=O/(names[k]+'-'+name+'.f32');f.write_bytes(arr.tobytes());X=arr.astype(float)/s;posed[names[k]]=X
   pinExact=bool(np.array_equal(arr[p0|p1],(z['Y'][p0|p1]*s).astype('<f4')))
  else:
   rawPos[names[k-2]]=X;f=O/(names[k-2]+'-raw-'+name+'.npz');np.savez_compressed(f,positionsMm=X,faces=z['F']);pinExact=True
  rec['sets'].append({'id':names[k%2],'raw':k>=2,'flowPinError0Mm':err0,'flowPinError1Mm':err1,'pinsExact':pinExact,'file':f.name,'sha256':H(f.read_bytes()),**surf(z,X)})
 B=W.copy();B[Iabd]=rawPos['v60PecAbd'];Y=np.vstack([B,X128[offset[-2]:offset[-1]]]);Jold=det(B,E)/(6*wt);Jnew=det(Y,T2)/d2
 diff=norm(Y[len(W):]-rigid(M,1));rec['material']={'old':volstats(Jold,wt),'refined':volstats(Jnew,d2),'trueFixedSurfaceMidpoints':int(trueMid.sum()),'trueFixedSurfaceMidpointErrorMm':float(diff[trueMid].max()),'allFixedInteriorChordMidpoints':int(interiorMid.sum()),'interiorChordMidpointErrorMm':float(diff[interiorMid].max()),'refinedParentsNegative':int((Jnew.reshape(-1,8)<=0).any(1).sum())}
 print('MATERIAL_RESULT',name,json.dumps(rec['material']),flush=True)
 for i,j in pairSpecs:
  x,y=body[i],body[j];A0=posed.get(i,x['Y']);B0=posed.get(j,y['Y']);source,stock=base[i,j];new=pair(A0,x,B0,y,i==j)
  rec['pairs'].append({'pair':[i,j],'source':len(source[0]),'stock':len(stock[0]),'candidate':len(new[0]),'newVsSource':len(new[0]-source[0]),'newVsStock':len(new[0]-stock[0]),'newUnresolvedVsSource':len(new[1]-source[1]),'newUnresolvedVsStock':len(new[1]-stock[1])})
 for (i,j),source in rawBase.items():
  x,y=raw[i],raw[j];new=pair(rawPos[i],x,rawPos[j],y,i==j);rec['rawPairs'].append({'pair':[i,j],'source':len(source[0]),'candidate':len(new[0]),'newVsSource':len(new[0]-source[0]),'newUnresolvedVsSource':len(new[1]-source[1])})
 rec['seconds']=time.monotonic()-t0;result.append(rec);print('FLOW_RESULT',json.dumps(rec),flush=True);(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'support':rec0,'intrinsicSurfaceTrajectorySamples':audit,'rows':result,'releaseReady':False},indent=2))
