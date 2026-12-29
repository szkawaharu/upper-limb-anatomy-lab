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
O=P('test-results/v077-pec-curved-adaptive1500');O.mkdir(parents=True,exist_ok=True)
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

# Higher-order local material representation of the same field. Source nodes
# and attachments unchanged; this is not a certificate of triangle-rendered
# surface, actual continuum, or physical device. Bernstein coefficient bounds
# are polynomial bounds in exact arithmetic; numerical fit errors reported.
from math import factorial
D=next(x.parent for x in P('/tmp/flow1500').rglob('receipt.json'));re=json.load(open(D/'receipt.json'));rng=np.random.default_rng(1500)
def get(alpha):
 row=next(x for x in re['rows']if x['parameter']==alpha);p=D/('union-material-parameter-'+str(alpha)+'.npz');assert H(p.read_bytes())==row['sha256'];return np.load(p)
def integrate_to(U,alpha,n):
 X=U.copy();dt=alpha/n
 for j in range(n):
  t=j*dt;k1=Fvel(X,t,20.,1.);k2=Fvel(X+k1*dt/2,t+dt/2,20.,1.);k3=Fvel(X+k2*dt/2,t+dt/2,20.,1.);k4=Fvel(X+k3*dt,t+dt,20.,1.);X+=dt*(k1+2*k2+2*k3+k4)/6
 return X
def simplex(k):
 return np.array([(i,j,l,k-i-j-l)for i in range(k+1)for j in range(k+1-i)for l in range(k+1-i-j)],int)
def exps(k):
 return np.array([(i,j,l)for i in range(k+1)for j in range(k+1-i)for l in range(k+1-i-j)],int)
def monomial(x,e):
 return np.prod(x[:,None,:]**e[None,:,:],axis=2)
def monograd(x,e):
 return np.stack([e[None,:,j]*np.prod(x[:,None,:]**np.maximum(e[None,:,:]-np.eye(3,dtype=int)[j][None,None,:],0),axis=2)for j in range(3)],axis=2)
def bernstein(b,idx,k):
 c=np.array([factorial(k)/np.prod([factorial(int(j))for j in i])for i in idx])
 return np.prod(b[:,None,:]**idx[None,:,:],axis=2)*c[None,:]
def field_degree(W,E,alpha,n,degree,evalb):
 grid=simplex(degree)/degree;P=np.einsum('ij,njk->nik',grid,W[E]);U,ix=np.unique(P.reshape(-1,3),axis=0,return_inverse=True);Y=integrate_to(U,alpha,n)[ix].reshape(P.shape)
 displ=Y-P # use displacement, not absolute coordinate, to limit cancellation.
 e=exps(degree);M=monomial(grid[:,1:],e);coeff=np.einsum('ij,njk->nik',np.linalg.inv(M),displ)
 A=W[E];restMat=np.stack([A[:,j]-A[:,0]for j in [1,2,3]],axis=2);inv=np.linalg.inv(restMat)
 def jac(b):
  g=monograd(b[:,1:],e)
  grad=np.einsum('npi,mpj->nmij',coeff,g)
  F=np.eye(3)+grad@inv[:,None,:,:]
  return np.linalg.det(F)
 vals=jac(evalb)
 d=3*(degree-1)
 if d==0:bound=vals[:,:1];fitErr=0.;condM=1.
 else:
  idx=simplex(d);b=idx/d;B=bernstein(b,idx,d);control=np.linalg.solve(B,jac(b).T).T
  verifyB=bernstein(evalb,idx,d);fitErr=float(np.max(abs((control@verifyB.T)-vals)));bound=control;condM=float(np.linalg.cond(B))
 sampleErr=float(np.max(abs(np.einsum('ij,njk->nik',M,coeff)-displ)))
 return vals,bound,{'degree':degree,'sampleNodes':len(grid),'uniqueFieldIntegrations':len(U),'monomialFitCondition':float(np.linalg.cond(M)),'sampleFitErrorMm':sampleErr,'bernsteinMatrixCondition':condM,'bernsteinReconstructionError':fitErr}

# A dyadic eight-child material partition. Split the central octahedron on
# the least-bad rest diagonal. The original tetrahedron domain is unchanged.
def partition(B,W):
 p=[B[i]for i in range(4)];p.extend([(B[i]+B[j])/2 for i,j in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]])
 p=np.asarray(p);c=[[0,4,5,6],[1,4,7,8],[2,5,7,9],[3,6,8,9]]
 options=[(4,9,[5,6,8,7]),(5,8,[4,6,9,7]),(6,7,[4,5,9,8])]
 best=None
 for a,b,ring in options:
  ii=np.array(c+[[a,b,ring[j],ring[(j+1)%4]]for j in range(4)],int);coords=p[ii]@W
  m=np.stack([coords[:,k]-coords[:,0]for k in [1,2,3]],axis=2);d=np.linalg.det(m);v=np.linalg.cond(m).max()
  if best is None or v<best[0]:best=(v,p[ii],d)
 assert best is not None
 # Eight equal-volume cells in the parent barycentric domain, exact dyadic
 # subdivision. Verify numerically in parametric (not ill-conditioned world) coordinates.
 C=best[1];x=C[:,:,1:];m=np.stack([x[:,k]-x[:,0]for k in [1,2,3]],axis=2);det=np.abs(np.linalg.det(m))
 x0=B[:,1:];vol=abs(np.linalg.det(np.stack([x0[k]-x0[0]for k in [1,2,3]],axis=1)))
 assert np.allclose(det,vol/8,rtol=1e-12,atol=1e-15)
 return C
rows=[]
for alpha,n in [(.02,32),(1.,64)]:
 z=get(alpha);W=z['sourceMm'];E=z['elements'];X=z['continuumNodePositionsMm']
 def de(P):
  A=P[E];return np.linalg.det(np.stack([A[:,k]-A[:,0]for k in [1,2,3]],axis=2))
 Jlin=de(X)/de(W);bad=np.flatnonzero((Jlin<.5)|(Jlin>2));neg=np.flatnonzero(Jlin<=0)
 idx=bad if alpha<1 else np.unique(np.r_[neg[np.argsort(Jlin[neg])[:6]],neg[np.argsort(abs(de(W)[neg]))[-6:]]])
 roots=W[E[idx]];active=[(i,np.eye(4))for i in range(len(idx))];passed=np.zeros(len(idx));positive=np.zeros(len(idx));counts=[]
 for depth in range(4):
  if not active:break
  # Bound a quadratic polynomial on each current child. Shared child points
  # use identical barycentric construction; source rest/attachments unchanged.
  B=np.array([b for _,b in active]);pidx=np.array([i for i,_ in active],int)
  coords=np.einsum('nij,njk->nik',B,roots[pidx])
  Wc=coords.reshape(-1,3);Ec=np.arange(len(Wc)).reshape(-1,4)
  sample=np.vstack([np.full(4,.25),.15+.4*np.eye(4),rng.dirichlet(np.full(4,2.),8)])
  vals,bounds,rec=field_degree(Wc,Ec,alpha,n,2,sample);lo=bounds.min(1);hi=bounds.max(1);ok=(lo>=.5)&(hi<=2);pos=lo>0
  # Use parametric volume fraction, not world sliver volume.
  u=B[:,:,1:];frac=abs(np.linalg.det(np.stack([u[:,k]-u[:,0]for k in [1,2,3]],axis=2)))
  remain=[];passChildren=int(ok.sum());positiveChildren=int(pos.sum())
  for j,(i,b) in enumerate(active):
   if ok[j]:
    passed[i]+=frac[j];positive[i]+=frac[j]
   elif depth==3:
    if pos[j]:positive[i]+=frac[j]
    remain.append((i,b))
   else:
    remain.extend((i,c)for c in partition(b,roots[i]))
  summary={'alpha':alpha,'depth':depth,'parents':len(idx),'activeChildren':len(active),'passedChildren':passChildren,'positiveChildren':positiveChildren,'fullParentBandBound':int((passed>1-1e-10).sum()),'meanCertifiedParentFraction':float(passed.mean()),'failedChildSamplePos':int(((vals>0).all(1)&~ok).sum()),'minimumChildBound':float(lo.min()),'maximumChildBound':float(hi.max()),'nextChildren':len(remain),'maxPolynomialReconstructionError':rec['bernsteinReconstructionError']}
  counts.append(summary);print('ADAPTIVE_CURVED_LEVEL',json.dumps(summary),flush=True)
  active=remain
  if len(active)>6000:break
 row={'parameter':alpha,'sampledParents':len(idx),'fullNumericalQuadraticBandBoundParents':int((passed>1-1e-10).sum()),'meanCertifiedParentFraction':float(passed.mean()),'minimumCertifiedParentFraction':float(passed.min()),'levels':counts,'remainingParents':sorted({int(idx[i])for i,_ in active})}
 rows.append(row);print('ADAPTIVE_CURVED_FINAL',json.dumps(row),flush=True);(O/'receipt.json').write_text(json.dumps({'scope':'Adaptive quadratic approximation of known space field, per-cell numerical bounds; not rigorous continuum or product approval','rows':rows,'releaseReady':False},indent=2))
