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
O=P('test-results/v077-three-early-stage1200');O.mkdir(parents=True,exist_ok=True)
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

# The derived clavicular rest mesh preserves all original fixed positions.
def findone(k):
 a=list(P('/tmp/clav-tets1130').rglob(k));assert len(a)==1;return a[0]
q=np.load(A/'v60PecAbd'/'component0-exact-tets.npz');qa={'W':q['nodesMm'],'E':q['elements'],'I':q['boundaryIndices'],'w':q['restVolume'],'pin':np.zeros(len(q['nodesMm']),bool)}
qa['pin'][qa['I']]=raw['v60PecAbd']['p1'];qc0=np.load(findone('quality-exact-tets.npz'));qc={'W':qc0['nodesMm'],'E':qc0['elements'],'I':qc0['boundaryIndices'],'w':qc0['restVolume'],'pin':np.zeros(len(qc0['nodesMm']),bool)};qc['pin'][qc['I']]=qc0['majorFixed']
qs0=np.load(next(P('/tmp/stern-tets1130').rglob('quality-exact-tets.npz')));qs={'W':qs0['nodesMm'],'E':qs0['elements'],'I':qs0['boundaryIndices'],'w':qs0['restVolume'],'pin':np.zeros(len(qs0['nodesMm']),bool),'origin':np.zeros(len(qs0['nodesMm']),bool)};qs['pin'][qs['I']]=raw['v60PecStern']['p1'][qs0['rawMajorIndices']];qs['origin'][qs['I']]=raw['v60PecStern']['p0'][qs0['rawMajorIndices']];assert np.array_equal(qs['W'][qs['I']][qs0['majorFixed']],raw['v60PecStern']['V'][qs0['rawMajorIndices']][qs0['majorFixed']]);assert np.array_equal(qa['W'][qa['I']],raw['v60PecAbd']['V'])
assert np.array_equal(qc['W'][qc['I']][qc0['majorFixed']],raw['v60PecClav']['V'][qc0['rawMajorIndices']][qc0['majorFixed']])

from determinant_guard0930 import determinant_coefficients,positive_segment,EPS
ss=(R/'pec_shared_cone1100.py').read_text();exec(compile(ss[:ss.index('out={}')],'shared','exec'))
mat={'v60PecAbd':qa,'v60PecClav':qc,'v60PecStern':qs}
major={'v60PecAbd':np.arange(len(raw['v60PecAbd']['V'])),'v60PecClav':qc0['rawMajorIndices'],'v60PecStern':qs0['rawMajorIndices']}
derived={}
for k in names:
 z=raw[k];m=mat[k];V=z['V'].copy();V[major[k]]=m['W'][m['I']]
 assert np.array_equal(V[z['p0']|z['p1']],z['V'][z['p0']|z['p1']])
 derived[k]={**z,'V':V}
 # Complete derived raw surface, including minor components. No topology removal.
 m['p0']=np.zeros(len(m['W']),bool);m['p1']=m['pin'].copy();m['p0'][m['I']]=z['p0'][major[k]]
 assert np.array_equal(m['W'][m['I']],V[major[k]])
 E=m['E'];W=m['W'];m['inv']=np.linalg.inv(np.stack([W[E[:,i]]-W[E[:,0]]for i in [1,2,3]],axis=2))
def deform(X,m):
 E=m['E'];return np.stack([X[E[:,i]]-X[E[:,0]]for i in [1,2,3]],axis=2)@m['inv']
spec=[(a,b)for j,a in enumerate(names)for b in names[j:]]
bases={}
for i,j in spec:
 a,b=derived[i],derived[j];bases[i,j]=pair(a['V'],a,b['V'],b,i==j)
sharedBase={k:audit(z['V'],z['F'])for k,z in derived.items()}
def shsets(a):return ({(z['shared'],*x)for z in a for x in z.get('hits',[])},{(z['shared'],*x)for z in a for x in z.get('uncertain',[])})
sharedBase={k:shsets(a)for k,a in sharedBase.items()}
# Integrate a common set: original full raw derived surfaces plus interior material nodes.
# Boundary nodes duplicated in raw and tet arrays are exact same source points.
order=names;Vall=np.concatenate([derived[k]['V']for k in order]+[mat[k]['W']for k in order]);offset=np.cumsum([0]+[len(derived[k]['V'])for k in order]+[len(mat[k]['W'])for k in order])
pin0=np.concatenate([derived[k]['p0']for k in order]+[mat[k]['p0']for k in order]);pin1=np.concatenate([derived[k]['p1']for k in order]+[mat[k]['p1']for k in order]);assert not (pin0&pin1).any();free=~(pin0|pin1)
U0,ix=np.unique(Vall[free],axis=0,return_inverse=True)
def advance(U,a,b,n):
 X=U.copy();dt=(b-a)/n
 for j in range(n):
  t=a+j*dt;k1=Fvel(X,t,20.,1.);k2=Fvel(X+k1*dt/2,t+dt/2,20.,1.);k3=Fvel(X+k2*dt/2,t+dt/2,20.,1.);k4=Fvel(X+k3*dt,t+dt,20.,1.);X+=dt*(k1+2*k2+2*k3+k4)/6
 return X
def combine(U,a):
 X=Vall.copy();X[free]=U[ix];X[pin0]=Vall[pin0];X[pin1]=rigid(Vall[pin1],a);return X
def inspect(X,a,previous):
 posed={};rows=[];certs=[];allOK=True
 for k,label in enumerate(order):
  z=derived[label];m=mat[label];Y=X[offset[k]:offset[k+1]];W=X[offset[k+3]:offset[k+4]];prior=previous[offset[k+3]:offset[k+4]];assert np.array_equal(W[m['I']],Y[major[label]])
  posed[label]=Y;J=np.linalg.det(deform(W,m));w=m['w'];bad=(J<.5)|(J>2);neg=J<=0
  co=determinant_coefficients(deform(prior,m),deform(W-prior,m));cert=positive_segment(co,1.);certs.append(cert)
  sh=shsets(audit(Y,z['F']));sh0,un0=sharedBase[label];shNew=len(sh[0]-sh0);shUnNew=len(sh[1]-un0)
  d={'id':label,'elements':len(J),'nonpositive':int(neg.sum()),'minJ':float(J.min()),'maxJ':float(J.max()),'bandOut':int(bad.sum()),'bandOutRestVolumeFrac':float(w[bad].sum()/w.sum()),'linearNumericSegmentPositive':bool(cert),'pin0Exact':bool(np.array_equal(Y[z['p0']],z['V'][z['p0']])),'pin1Exact':bool(np.array_equal(Y[z['p1']],rigid(z['V'][z['p1']],a))),'sourceShared':len(sh0),'newShared':shNew,'newSharedUncertain':shUnNew,**surf(z,Y)}
  rows.append(d);allOK&=d['nonpositive']==0 and d['bandOut']==0 and cert and shNew==0 and shUnNew==0 and d['areaBandOut']==0 and d['edgeBandOut']==0
 pairs=[]
 for i,j in spec:
  x,y=derived[i],derived[j];h0,u0,_=bases[i,j];h,u,_=pair(posed[i],x,posed[j],y,i==j);d={'pair':[i,j],'source':len(h0),'candidate':len(h),'newVsSource':len(h-h0),'newUncertain':len(u-u0),'removed':len(h0-h)};pairs.append(d);allOK&=d['newVsSource']==0 and d['newUncertain']==0
 return rows,pairs,bool(allOK)
rows=[];last=0.;U=U0.copy();prev=combine(U,last);best=None
# This is diagnostic field evaluation from rest, not accepted physical geometry.
# A failed geometric sample is never promoted to a valid continuation point.
for a in [.00025,.000625,.00125,.0025,.005,.01,.02,.04,.08,.12]:
 t0=time.monotonic();n=max(1,int(np.ceil((a-last)/.0025)));half=advance(U,last,a,n);fine=advance(U,last,a,n*2);err=norm(fine-half);Y=combine(fine,a);m,p,ok=inspect(Y,a,prev)
 rec={'a':a,'nFine':2*n,'incrementMaxConvergenceMm':float(err.max()),'incrementP95Mm':float(np.quantile(err,.95)),'strictNumericalSurfaceVolumeContact':ok,'material':m,'pairs':p,'seconds':time.monotonic()-t0}
 rows.append(rec);print('EARLY_RESULT',json.dumps(rec),flush=True)
 if ok and (best is None or a>best['a']):
  best={'a':a,'index':len(rows)-1};np.savez_compressed(O/'best-static-diagnostic.npz',coordinatesMm=Y,a=a,offset=offset);best['sha']=H((O/'best-static-diagnostic.npz').read_bytes())
 # For reporting, preserve small exact failed diagnostic states as independent evidence.
 if a in [.000625,.0025,.02,.12]:
  f=O/(f'diagnostic-a{a:g}.npz');np.savez_compressed(f,coordinatesMm=Y,a=a,offset=offset);rec['diagnosticSHA']=H(f.read_bytes())
 (O/'receipt.json').write_text(json.dumps({'scope':'Common field from source rest; static numeric parameter, not human shoulder angle. No bones or clinical qualification. Original rest overlaps are not absolute acceptance.','sourceDerived':True,'baselinePairs':[{'pair':[i,j],'source':len(bases[i,j][0]),'unresolved':len(bases[i,j][1])}for i,j in spec],'rows':rows,'best':best,'releaseReady':False},indent=2))
 U=fine;last=a;prev=Y
