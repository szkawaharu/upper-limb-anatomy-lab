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
O=P('test-results/v077-pec-union-shared1430');O.mkdir(parents=True,exist_ok=True)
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

# Exact unmodified raw principal union, with explicit parent and region IDs.
# For source points that occur verbatim in prior raw pose artifacts, reuse the
# exact prior values. Only new union-intersection coordinates are integrated.
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
UF=folder('union1430')/'raw-principal-union.npz';assert H(UF.read_bytes())=='632c07d01df32c4ffc6da19b40ba6d94194d1ee7b06ef6f8508eec0abb6a35a0';qq=np.load(UF)
oldV=qq['positionsMm'];V,vm=np.unique(oldV,axis=0,return_inverse=True);F=vm[qq['faces']];reg=qq['region'];par=qq['originalFace']
assert np.array_equal(V[F],oldV[qq['faces']])
A0=np.concatenate([raw[k]['V']for k in names]);offs=np.cumsum([0]+[len(raw[k]['V'])for k in names]);srcMap={tuple(x):i for i,x in enumerate(A0)}
allUnion=len(V);shared=np.array([srcMap.get(tuple(x),-1)for x in V],int);new=shared<0
print('UNION_FIELD_SOURCE',json.dumps({'sourceVertices':len(V),'priorRawCoordinateExact':int((~new).sum()),'newIntersectionPoints':int(new.sum()),'faces':len(F),'regions':{str(i):int((reg==i).sum())for i in range(3)}}),flush=True)
# Keep all source minor components, including zero-volume surfaces.
minor={}
for i,k in enumerate(names):
 z=raw[k]
 if k=='v60PecAbd':major=np.arange(len(z['V']))
 else:major=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')))['rawMajorIndices']
 mask=np.ones(len(z['V']),bool);mask[major]=False;ids=np.flatnonzero(mask);mf=z['F'][mask[z['F']].all(1)];assert (mask[z['F']].all(1)|(~mask[z['F']]).all(1)).all()
 m=np.full(len(z['V']),-1,int);m[ids]=np.arange(len(ids));minor[k]={'ids':ids,'faces':m[mf]}
 print('UNION_MINOR_PRESERVE',json.dumps({'id':k,'points':len(ids),'faces':len(mf),'fixed':int((z['p0'][ids]|z['p1'][ids]).sum())}),flush=True)
baseVel=Fvel
def biasVel(x,t,sigma,strength):
 Q,z=T(t);C,c=TC(t);d0=S0.query(x);d1=S1.query(Q.inv().apply(x-z));dcx=C.inv().apply(x-c)
 dc=np.minimum(tc.query(dcx)[0],SC.query(dcx)+4.)
 ds=np.minimum(d0,np.hypot(softTree.query(x)[0],8.));h=(ds**2/np.maximum(ds**2+d1**2,1e-30))**1.5
 g=smooth(d0/6.)*smooth(d1/6.);wc=strength*g*np.exp(-.5*(dc/sigma)**2)
 return ((1-wc)*h)[:,None]*(np.cross(rv,x)+v)+wc[:,None]*(np.cross(cv,x)+ct)
out=[]
for kind,dirn,vel in [('threeSurface','three1430',baseVel),('shapeBias','bias1430',biasVel)]:
 R0=folder(dirn);rows=json.load(open(R0/'receipt.json'))['rows'][0]['sets'];pose={}
 for k in names:
  rec=next(x for x in rows if x['id']==k and x['raw']);f=R0/rec['file'];assert H(f.read_bytes())==rec['sha256'];z=np.load(f);assert np.array_equal(z['faces'],raw[k]['F']);pose[k]=z['positionsMm']
 old=np.concatenate([pose[k]for k in names]);x=V.copy();x[~new]=old[shared[~new]]
 # Any exactly coinciding original source vertices must remain one coordinate
 # in the union. Verify they are already numerically consistent.
 VV,ix,ii=np.unique(A0,axis=0,return_index=True,return_inverse=True)
 duplicateChange=norm(old-old[ix][ii]);duplicateDelta=float(duplicateChange.max());groupDelta=np.zeros(len(VV));np.maximum.at(groupDelta,ii,duplicateChange)
 conflicted=np.zeros(len(V),bool);conflicted[~new]=groupDelta[ii[shared[~new]]]>1e-9
 # Any pre-existing hard fixed point keeps its exact physical trajectory.
 # Same-coordinate free duplicates are recomputed once, not silently averaged.
 zs=set(map(tuple,zero));os=set(map(tuple,one));assert not zs.intersection(os)
 fix0=np.array([tuple(z)in zs for z in V]);fix1=np.array([tuple(z)in os for z in V])
 compute=(new|conflicted)&~(fix0|fix1)
 Fvel=vel
 x32=integrate(V[compute],32,20.,1.);x64=integrate(V[compute],64,20.,1.);x[compute]=x64;x[fix0]=V[fix0];x[fix1]=rigid(V[fix1],1)
 conv=norm(x32-x64);row={'variant':kind,'intersectionPoints':int(new.sum()),'recomputedConflictingOriginalCoordinates':int(conflicted.sum()),'priorConflictingSourceGroups':int((groupDelta>1e-9).sum()),'maxIntegrationChangeMm':float(conv.max()),'p95IntegrationChangeMm':float(np.quantile(conv,.95)),'identicalSourceCoordinatesDeltaMm':duplicateDelta,'exactBoundaryOrigin':int(fix0.sum()),'exactBoundaryInsertion':int(fix1.sum()),'files':[]}
 # Store the actual common shared union and every source minor component for
 # research-only rendering. All labels remain selectable as distinct muscles.
 file=O/(kind+'-union-global.npz');np.savez_compressed(file,positionsMm=x,sourceMm=V,faces=F,region=reg,originalFace=par)
 row['globalSha']=H(file.read_bytes())
 for i,k in enumerate(names):
  fs=F[reg==i];vid=np.unique(fs);remap=np.full(len(V),-1,int);remap[vid]=np.arange(len(vid));f0=remap[fs];m=minor[k];PV=np.vstack([x[vid],pose[k][m['ids']]]);PF=np.vstack([f0,m['faces']+len(vid)])
  # Individual original raw muscle variant remains available for direct comparison.
  for tag,P0,F0 in [(kind+'Union',PV,PF),(kind+'Raw',pose[k],raw[k]['F'])]:
   ff=O/(tag+'-'+k+'.npz');np.savez_compressed(ff,positionsMm=P0,faces=F0)
   row['files'].append({'variant':tag,'id':k,'name':ff.name,'sha256':H(ff.read_bytes()),'vertices':len(P0),'faces':len(F0),'minorIncluded':len(m['faces'])if tag.endswith('Union')else None})
  # Every originally fixed visible union node uses its exact saved prior position.
  pin0=raw[k]['p0']|raw[k]['p1'];origPin=raw[k]['V'][pin0]
  d,j=cKDTree(V).query(origPin);match=d==0
  assert np.max(norm(x[j[match]]-pose[k][pin0][match]),initial=0)<1e-9
  row.setdefault('pinWitnesses',[]).append({'id':k,'originalFixedCopies':int(pin0.sum()),'onUnionExactCoords':int(match.sum()),'maxPinnedPositionDiffMm':float(np.max(norm(x[j[match]]-pose[k][pin0][match]),initial=0))})
 out.append(row);print('UNION_FIELD_RESULT',json.dumps(row),flush=True)
 (O/'receipt.json').write_text(json.dumps({'scope':'Actual raw source union joint shared point field, every original minor component retained, no release; rendered separately later','rows':out,'releaseReady':False},indent=2))
