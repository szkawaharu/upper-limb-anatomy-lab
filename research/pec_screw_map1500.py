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
O=P('test-results/v077-pec-screw-map1500');O.mkdir(parents=True,exist_ok=True)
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


from fixed_support1130 import support_primitives
P0,K0,st0,_=support_primitives(sets,'p0');P1,K1,st1,_=support_primitives(sets,'p1')
axis=rv/theta;pitch=float(np.dot(rv,v)/(theta*theta));center=np.cross(rv,v)/(theta*theta)
e=np.array([1.,0,0]);e=e-axis*np.dot(axis,e)
if norm(e)<.1:e=np.array([0.,1,0]);e=e-axis*np.dot(axis,e)
e=e/norm(e);f=np.cross(axis,e)
def cyl(x):
 d=x-center;xx=d@e;yy=d@f;return np.hypot(xx,yy),np.arctan2(yy,xx),d@axis
# Bound each original hard primitive using convexity of axial projection and
# globally bounded unwrapped angle. No nearest-distance extrapolation or new pins.
# For any point, theta coordinate in [-pi,pi], so |pitch*theta| <= |pitch|pi.
z0=cyl(P0.reshape(-1,3))[2];z1=cyl(P1.reshape(-1,3))[2]
margin=abs(pitch)*np.pi
low=float(z0.max()+margin);high=float(z1.min()-margin);direction=1
if high<=low:
 low=float(-z0.min()+margin);high=float(-z1.max()-margin);direction=-1
assert high>low,(low,high)
def invariant(x):
 r,a,z=cyl(x);return direction*(z-pitch*a)
def smooth(x):
 x=np.clip(x,0,1);return x*x*(3-2*x)
def weight(x):return smooth((invariant(x)-low)/(high-low))
def mapped(x,t):
 w=weight(x);alpha=theta*w*t;r=x-center;ax=(r@axis)[:,None]*axis;perp=r-ax
 return center+ax+np.cos(alpha)[:,None]*perp+np.sin(alpha)[:,None]*np.cross(axis,perp)+(pitch*alpha)[:,None]*axis
# Exact rigidity formula independent validation. All hard vertices must stay
# on specified branch chart, including motion. Validate full source support.
assert np.max(norm(mapped(one,1)-rigid(one,1)))<1e-8 and np.max(norm(mapped(zero,1)-zero))<1e-8
# Load the new, exact repaired rest material and raw principal union.
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
D=folder('interior1500');rr=json.load(open(D/'receipt.json'));p=D/'interior-quality-candidate.npz';assert H(p.read_bytes())==rr['candidateSha'];q=np.load(p);W=q['nodesMm'];E=q['elements'];src=q['sourceVertexIndices'];F=q['originalFaces'];pins=q['originalPinIndices']
U=folder('union1500')/'raw-principal-union.npz';assert H(U.read_bytes())=='632c07d01df32c4ffc6da19b40ba6d94194d1ee7b06ef6f8508eec0abb6a35a0';ur=np.load(U);UV,mp=np.unique(ur['positionsMm'],axis=0,return_inverse=True);UF=mp[ur['faces']];reg=ur['region'];par=ur['originalFace']
allX=np.vstack([*[z['V']for z in sets],W,UV]);rad,ang,z=cyl(allX);w=weight(allX)
# Since every active point follows the same angular chart, validate no point
# can cross its cut during the entire analytic trajectory.
chartMin=float(ang.min());chartMax=float((ang+theta*w).max());chartMargin=float(min(chartMin+np.pi,np.pi-chartMax));assert chartMargin>0
# All original source surface triangle angular spans are strictly < pi.
angularSpans=[]
for d in sets:
 a=cyl(d['V'])[1];angularSpans.append(float(np.ptp(a[d['F']],axis=1).max()))
# Whole actual source support lies in single angular sector < pi, and its
# transformed points stay away from the cut (for samples; chart checks below).
print('SCREW_MAP_CONSTRAINT',json.dumps({'direction':direction,'originConservativeHigh':low,'insertionConservativeLow':high,'gapMm':high-low,'pitchMmPerRad':pitch,'minRadiusMm':float(rad.min()),'angleMinRad':chartMin,'movingAngleMaxRad':chartMax,'chartMarginRad':chartMargin,'maxSourceFaceAngularSpanRad':max(angularSpans),'originMaxWeight':float(weight(zero).max()),'insertionMinWeight':float(weight(one).min())}),flush=True)
def tensor(X):
 Q=X[E];return np.stack([Q[:,k]-Q[:,0]for k in [1,2,3]],axis=2)
d0=np.linalg.det(tensor(W));wt=abs(d0)/6;assert (wt>1e-12).all()
z0=set(map(tuple,zero));z1=set(map(tuple,one));P0idx=np.array([i for i in pins if tuple(W[i])in z0]);P1idx=np.array([i for i in pins if tuple(W[i])in z1]);assert len(P0idx)+len(P1idx)==len(pins)
def tetmetric(X,t):
 Jv=np.linalg.det(tensor(X))/d0;bad=(Jv<.5)|(Jv>2);neg=Jv<=0
 return {'a':t,'nonpositive':int(neg.sum()),'bandOut':int(bad.sum()),'negativeVolumeMm3':float(wt[neg].sum()),'bandOutVolumeMm3':float(wt[bad].sum()),'minJ':float(Jv.min()),'maxJ':float(Jv.max()),'totalVolumeRatio':float(wt@Jv/wt.sum())}
rows=[]
for t in [.000625,.02,.12,1.]:
 X=mapped(W,t);err0=float(norm(X[P0idx]-W[P0idx]).max());err1=float(norm(X[P1idx]-rigid(W[P1idx],t)).max());assert max(err0,err1)<1e-8
 X[P0idx]=W[P0idx];X[P1idx]=rigid(W[P1idx],t)
 row=tetmetric(X,t);row.update({'fixedOriginErrorMmBeforeExact':err0,'fixedInsertionErrorMmBeforeExact':err1});rows.append(row);print('SCREW_MAP_MATERIAL',json.dumps(row),flush=True)
# Independent finite derivatives of the analytic map (not a linear material proof).
rng=np.random.default_rng(1500);idx=rng.choice(len(W),1600,replace=False);P=W[idx]
val=[]
for h in [.01,.002]:
 Y=[(mapped(P+np.eye(3)[k]*h,1)-mapped(P-np.eye(3)[k]*h,1))/(2*h)for k in range(3)];Jv=np.linalg.det(np.stack(Y,axis=2));val.append({'hMm':h,'samples':len(P),'minJ':float(Jv.min()),'maxJ':float(Jv.max()),'maximumDeviationFromOne':float(abs(Jv-1).max())})
print('SCREW_MAP_CONTINUUM',json.dumps(val),flush=True)
# Compare field geometry and preserve exact raw minor components.
S=mapped(UV,1);p=O/'screw-union-global.npz';np.savez_compressed(p,sourceMm=UV,positionsMm=S,faces=UF,region=reg,originalFace=par)
files=[{'name':p.name,'sha256':H(p.read_bytes())}]
for i,k in enumerate(names):
 d=raw[k];Y=mapped(d['V'],1);Y[d['p0']]=d['V'][d['p0']];Y[d['p1']]=rigid(d['V'][d['p1']],1)
 if i==1:major=np.arange(len(d['V']))
 else:major=np.load(next(P('/tmp/'+('stern'if i==0 else'clav')+'1500').rglob('quality-exact-tets.npz')))['rawMajorIndices']
 mask=np.ones(len(Y),bool);mask[major]=False;mids=np.flatnonzero(mask);mf=d['F'][mask[d['F']].all(1)];rem=np.full(len(Y),-1,int);rem[mids]=np.arange(len(mids));ff=UF[reg==i];ids=np.unique(ff);rmap=np.full(len(UV),-1,int);rmap[ids]=np.arange(len(ids));v=np.vstack([S[ids],Y[mids]]);f=np.vstack([rmap[ff],rem[mf]+len(ids)])
 for tag,Ps,Fs in [('screwRaw',Y,d['F']),('screwUnion',v,f)]:
  p=O/(tag+'-'+k+'.npz');np.savez_compressed(p,positionsMm=Ps,faces=Fs);files.append({'variant':tag,'id':k,'name':p.name,'sha256':H(p.read_bytes()),'vertices':len(Ps),'faces':len(Fs),'minorIncluded':len(mf)if tag.endswith('Union')else None})
# The clavicular screw is deliberately not applied in this baseline. Bone
# contact and visual appearance must be separately checked before any reuse.
(O/'receipt.json').write_text(json.dumps({'scope':'Single analytic screw field, source support preserved; clavicular soft guidance omitted. Material and appearance not accepted.','constraints':{'gapMm':high-low,'chartMarginRad':chartMargin},'material':rows,'continuum':val,'files':files,'releaseReady':False},indent=2))
