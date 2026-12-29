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
O=P('test-results/v077-three-normal-guided1230');O.mkdir(parents=True,exist_ok=True)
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

from fixed_support1130 import Support,support_primitives,L,D,I
import ctypes,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
L.support_witness.argtypes=[ctypes.c_void_p,D,ctypes.c_int,D,D,I];L.support_witness.restype=None
P0,K0,st0,_=support_primitives(sets,'p0');P1,K1,st1,_=support_primitives(sets,'p1');S0=Support(P0,K0);S1=Support(P1,K1)
# Clavicular origin is not fixed (no original zero-weight vertex). The nearby
# existing low weights and exact source clavicle surface enter as soft guidance only.
softC=np.unique(np.concatenate([z['V'][z['w']<.14]for k,z in enumerate(sets)if k%3==2]),axis=0);tc=cKDTree(softC)
f=P('/tmp/upper-limb-atlas/FMA13322.stl');b=f.read_bytes();assert H(b)=='f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'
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

# Additional *soft* guidance from exact source surfaces. No new attachment is
# inferred: the original pin sets are untouched, and free-point guidance is
# bounded away from a hard constraint. R5 cartilage and sternum stay static.
def source_bone(id,sha):
 b=P('/tmp/upper-limb-atlas/'+id+'.stl').read_bytes();assert H(b)==sha
 n=int.from_bytes(b[80:84],'little');assert len(b)==84+50*n
 z=np.frombuffer(b[84:],dt)['v'].reshape(-1,3).astype(float)
 tri=np.c_[-(z[:,0]+14),1.70/s+z[:,2]-1341,z[:,1]+72+.08/s].reshape(-1,3,3)
 return tri
Hbone=source_bone('FMA23130','6e26ad2b9794b136000abe2cc0b54cade989b943214e2149732cc2db2e337dce')
SH=Support(Hbone,np.full(len(Hbone),3))
class Witness:
 def __init__(self,tri):
  self.S=Support(tri,np.full(len(tri),3));self.lo=tri.min((0,1));self.hi=tri.max((0,1));q=tri-tri.mean((0,1));vol=np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6
  assert abs(vol)>1e-6
  n=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])*np.sign(vol);self.n=n/np.maximum(norm(n)[:,None],1e-30);self.vol=float(vol)
 def query(self,x):
  x=np.ascontiguousarray(x,dtype=np.float64);ds=np.empty(len(x));p=np.empty_like(x);f=np.empty(len(x),np.int32);L.support_witness(self.S.ptr,x,len(x),ds,p,f)
  n=self.n[f];z=x-p;sig=np.einsum('ij,ij->i',z,n);g=np.where((abs(sig)>1e-10)[:,None],np.sign(sig)[:,None]*z/np.maximum(ds[:,None],1e-30),n)
  return ds,p,g,sig
specB=[('R5','FMA8066','692ce079c288c646d05f30bd656554c2ea5efb382390a2cfa5f1f3215a57fb4c'),('cartR5','FMA8070','4806b779a0c7ff894f258172c8d38ea27773846dfde5c3dbc4ec1970efc934aa'),('sternalBody','FMA7487','33488974f006fbf6404b7c3b095fac3502cd4c2abc787293eaf21e4c84193a90')]
static=[(n,Witness(source_bone(f,h)))for n,f,h in specB]
# Independent nearest-distance and signed gradient cross-check on actual source
# and original posed sample locations. This is not a clinical orientation claim.
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
idrig={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
rng=np.random.default_rng(1230)
N0=np.concatenate([raw['v60PecStern']['V'],body['v60PecStern']['Y']]);checks=[]
for (name,W),(_,fn,sha)in zip(static,specB):
 z=N0[((N0>=W.lo-10)&(N0<=W.hi+10)).all(1)];z=z[rng.choice(len(z),min(700,len(z)),replace=False)];d,p,g,sg=W.query(z);exact=W.S.query(z);assert np.array_equal(d,exact)
 B=Bone(fn+'.stl',idrig);sd=np.array([B.d.EvaluateFunction(v)for v in z]);grad=B.grad(z);valid=(abs(sd)>1e-5)&(abs(sg)>1e-10);dots=np.einsum('ij,ij->i',g,grad)
 rec={'bone':name,'sourceSignedVolume':W.vol,'samples':len(z),'distanceWitnessErrorMm':float(abs(norm(z-p)-d).max()),'independentAbsDistanceErrorMm':float(abs(abs(sd)-d).max()),'signedDisagreements':int((np.sign(sd[valid])!=np.sign(sg[valid])).sum()),'valid':int(valid.sum()),'gradientOpposed':int((dots[valid]<0).sum())}
 checks.append(rec);print('NORMAL_WITNESS',json.dumps(rec),flush=True);assert rec['distanceWitnessErrorMm']<1e-7 and rec['independentAbsDistanceErrorMm']<1e-6 and rec['signedDisagreements']<=max(1, .01*rec['valid']) and rec['gradientOpposed']<=max(1,.01*rec['valid'])
def Fvel(x,t,sigma,strength):
 Q,z=T(t);C,c=TC(t);d0=S0.query(x);d1=S1.query(Q.inv().apply(x-z));dcx=C.inv().apply(x-c)
 dc=np.minimum(tc.query(dcx)[0],SC.query(dcx)+4.)
 ds=np.minimum(d0,np.hypot(softTree.query(x)[0],8.));h=smooth(ds/np.maximum(ds+d1,1e-30))
 g=smooth(d0/6.)*smooth(d1/6.);wc=strength*g*np.exp(-.5*(dc/sigma)**2)
 # Move near-humerus free material more coherently with humeral motion;
 # avoid introducing hard pins and protect both true hard source sets.
 dh=SH.query(Q.inv().apply(x-z));gH=.90*np.exp(-.5*(dh/7.)**2)*smooth(d0/6.)
 h=h+(1-h)*gH;wc=wc*(1-gH)
 vel=((1-wc)*h)[:,None]*(np.cross(rv,x)+v)+wc[:,None]*(np.cross(cv,x)+ct)
 # Preserve tangential motion instead of damping all components. Only remove
 # a smooth fraction of inward normal velocity near each static bone, using
 # the original fixed-support taper (zero at all genuine fixed features).
 for name,W in static:
  ix=np.flatnonzero(((x>=W.lo-10)&(x<=W.hi+10)).all(1)&(g>1e-25))
  if not len(ix):continue
  d,p,n,sg=W.query(x[ix]);w=.98*(1-smooth(d/10.))*g[ix];normal=np.einsum('ij,ij->i',vel[ix],n)
  vel[ix]-=(w*np.minimum(normal,0))[:,None]*n
 return vel
def integrate(V,n,sigma,strength):
 X=V.copy();dt=1/n
 for j in range(n):
  t=j*dt;k1=Fvel(X,t,sigma,strength);k2=Fvel(X+k1*dt/2,t+dt/2,sigma,strength);k3=Fvel(X+k2*dt/2,t+dt/2,sigma,strength);k4=Fvel(X+k3*dt,t+dt,sigma,strength);X+=dt*(k1+2*k2+2*k3+k4)/6
  if (j+1)%8==0:print('THREE_PROGRESS',n,j+1,flush=True)
 return X
# Exact field velocity at all hard support feature locations at several times.
check=[]
for flag,S in [('p0',S0),('p1',S1)]:
 X=np.concatenate([S.P.reshape(-1,3),S.P.mean(1)]);X=np.unique(X,axis=0);err=[]
 for t in [0,.25,.5,.75,1]:
  Z=rigid(X,t)if flag=='p1'else X;target=np.cross(rv,Z)+v if flag=='p1'else np.zeros_like(Z);err.append(float(norm(Fvel(Z,t,20.,1.)-target).max()))
 check.append({'flag':flag,'samples':len(X),'timeSamples':5,'maxVelocityErrorMm':max(err)})
print('THREE_SUPPORT',json.dumps({'origin':st0,'insertion':st1,'softClaviclePoints':len(softC),'actualClavicleTriangles':len(clavT),'hardFeatureVelocity':check}),flush=True)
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

pairSpecs=[(i,j)for i,j in [('v60PecStern','v60PecStern'),('v60PecAbd','v60PecAbd'),('v60PecClav','v60PecClav'),('v60PecStern','v60PecAbd'),('v60PecStern','v60PecClav'),('v60PecAbd','v60PecClav'),('v60PecStern','v59Lat'),('v60PecAbd','v59Lat'),('v60PecClav','v59Lat')]]
base={}
for i,j in pairSpecs:
 x,y=body[i],body[j];base[i,j]=(pair(x['V'],x,y['V'],y,i==j),pair(x['Y'],x,y['Y'],y,i==j))
rawBase={}
for i,j in pairSpecs:
 if i not in raw or j not in raw:continue
 x,y=raw[i],raw[j];rawBase[i,j]=pair(x['V'],x,y['V'],y,i==j)

# The derived clavicular rest mesh preserves all original fixed positions.
def findone(k):
 a=list(P('/tmp/clav-tets1130').rglob(k));assert len(a)==1;return a[0]
q=np.load(A/'v60PecAbd'/'component0-exact-tets.npz');qa={'W':q['nodesMm'],'E':q['elements'],'I':q['boundaryIndices'],'w':q['restVolume'],'pin':np.zeros(len(q['nodesMm']),bool)}
qa['pin'][qa['I']]=raw['v60PecAbd']['p1'];qc0=np.load(findone('quality-exact-tets.npz'));qc={'W':qc0['nodesMm'],'E':qc0['elements'],'I':qc0['boundaryIndices'],'w':qc0['restVolume'],'pin':np.zeros(len(qc0['nodesMm']),bool)};qc['pin'][qc['I']]=qc0['majorFixed']
qs0=np.load(next(P('/tmp/stern-tets1130').rglob('quality-exact-tets.npz')));qs={'W':qs0['nodesMm'],'E':qs0['elements'],'I':qs0['boundaryIndices'],'w':qs0['restVolume'],'pin':np.zeros(len(qs0['nodesMm']),bool),'origin':np.zeros(len(qs0['nodesMm']),bool)};qs['pin'][qs['I']]=raw['v60PecStern']['p1'][qs0['rawMajorIndices']];qs['origin'][qs['I']]=raw['v60PecStern']['p0'][qs0['rawMajorIndices']];assert np.array_equal(qs['W'][qs['I']][qs0['majorFixed']],raw['v60PecStern']['V'][qs0['rawMajorIndices']][qs0['majorFixed']]);assert np.array_equal(qa['W'][qa['I']],raw['v60PecAbd']['V'])
assert np.array_equal(qc['W'][qc['I']][qc0['majorFixed']],raw['v60PecClav']['V'][qc0['rawMajorIndices']][qc0['majorFixed']])
Vall=np.concatenate([z['V']for z in sets]+[qa['W'],qc['W'],qs['W']]);off=np.cumsum([0]+[len(z['V'])for z in sets]+[len(qa['W']),len(qc['W']),len(qs['W'])]);p0=np.concatenate([z['p0']for z in sets]+[np.zeros(len(qa['W']),bool),np.zeros(len(qc['W']),bool),qs['origin']]);p1=np.concatenate([z['p1']for z in sets]+[qa['pin'],qc['pin'],qs['pin']]);free=~(p0|p1)
# Identical source positions use a single integration, even where raw and tetra
# material vertices duplicate, making the field check reproducible and cheaper.
U,ui=np.unique(Vall[free],axis=0,return_inverse=True)
def go(n):
 X=Vall.copy();X[free]=integrate(U,n,20.,1.)[ui];X[p0]=Vall[p0];X[p1]=rigid(Vall[p1],1);return X
X32=go(32);X64=go(64);con=norm(X32-X64);rec={'name':'threeSurfaceBoneNormal','numericConvergenceMaxMm':float(con.max()),'numericConvergenceP95Mm':float(np.quantile(con,.95)),'hardFeatureVelocity':check,'witnessChecks':checks,'sets':[],'pairs':[],'rawPairs':[],'material':[]}
posed={};rawPos={}
for k,z in enumerate(sets):
 X=X64[off[k]:off[k+1]].copy();V=z['V'];p0=z['p0'];p1=z['p1'];err0=float(norm(X[p0]-V[p0]).max())if p0.any()else 0.;err1=float(norm(X[p1]-rigid(V[p1],1)).max())if p1.any()else 0.;assert err0<1e-9 and err1<1e-9
 if k<3:
  X[p0|p1]=z['Y'][p0|p1];arr=(X*s).astype('<f4');arr[p0|p1]=(z['Y'][p0|p1]*s).astype('<f4');f=O/(names[k]+'-boneNormal.f32');f.write_bytes(arr.tobytes());X=arr.astype(float)/s;posed[names[k]]=X;pinExact=bool(np.array_equal(arr[p0|p1],(z['Y'][p0|p1]*s).astype('<f4')))
 else:
  rawPos[names[k-3]]=X;f=O/(names[k-3]+'-raw-boneNormal.npz');np.savez_compressed(f,positionsMm=X,faces=z['F']);pinExact=True
 rec['sets'].append({'id':names[k%3],'raw':k>=3,'flowPinError0Mm':err0,'flowPinError1Mm':err1,'pinsExact':pinExact,'file':f.name,'sha256':H(f.read_bytes()),**surf(z,X)})
for k,(label,m)in enumerate([('v60PecAbd',qa),('v60PecClav',qc),('v60PecStern',qs)],6):
 X=X64[off[k]:off[k+1]];E=m['E'];w=m['w'];J=np.linalg.det(np.stack([X[E[:,j]]-X[E[:,0]]for j in [1,2,3]],axis=2))/(6*w);n=J<=0;b=(J<.5)|(J>2);rec['material'].append({'id':label,'elements':len(E),'nonpositive':int(n.sum()),'minJ':float(J.min()),'bandOut':int(b.sum()),'negativeRestVolumeFrac':float(w[n].sum()/w.sum()),'bandOutRestVolumeFrac':float(w[b].sum()/w.sum()),'totalVolumeRatio':float(w@J/w.sum())})
for i,j in pairSpecs:
 x,y=body[i],body[j];A0=posed.get(i,x['Y']);B0=posed.get(j,y['Y']);source,stock=base[i,j];new=pair(A0,x,B0,y,i==j);rec['pairs'].append({'pair':[i,j],'source':len(source[0]),'stock':len(stock[0]),'candidate':len(new[0]),'newVsSource':len(new[0]-source[0]),'newVsStock':len(new[0]-stock[0]),'newUnresolvedVsSource':len(new[1]-source[1]),'newUnresolvedVsStock':len(new[1]-stock[1])})
for (i,j),source in rawBase.items():
 x,y=raw[i],raw[j];new=pair(rawPos[i],x,rawPos[j],y,i==j);rec['rawPairs'].append({'pair':[i,j],'source':len(source[0]),'candidate':len(new[0]),'newVsSource':len(new[0]-source[0]),'newUnresolvedVsSource':len(new[1]-source[1])})
print('THREE_FLOW_RESULT',json.dumps(rec),flush=True);(O/'receipt.json').write_text(json.dumps({'scope':'Same field for all three; humeral soft guide and static normal-only correction of exact R5, cartilage, sternum; original pins only','rows':[rec],'releaseReady':False},indent=2))
