"""Small-angle geometric neighbor-contact correction in common grid.
Use exact source separating axes for actual source-separated original
parent witnesses; solve minimum smooth nodal displacement with actual
stock neighbor bounds. True owners/humeral support/boundary fixed;
neutral stationary witness nodes only geometric, allowed to follow new
contact constraints. Independent exact material and collision tests required."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys
from fractions import Fraction as Q
from functools import lru_cache
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.optimize import minimize
D=Path('../../work1300/results');B=Path('../../work1300/low025');P=Path('/tmp/native-lat-field0200');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];angle=.25
g=np.load(D/f'low-{mode}-0.25-0.081300.npz');spt=np.load(D/f'low-grid-owner-{mode}1300.npz');W=g['mapped'];lo=g['origin'];n=g['sourceShape'];h=float(g['step']);N=int(np.prod(n));node=lo+np.stack(np.unravel_index(np.arange(N),tuple(n)),1)*h;flat=W.reshape(-1,3)
locked=np.unique(np.r_[spt['humerus'],spt['scapula'],spt['boundary']]);free=np.setdiff1d(np.arange(N),locked);mp=np.full(N,-1,int);mp[free]=np.arange(len(free))
part=np.load(B/'compact-common-partition1200.npz');F=part['faces'];used=part['used'];parent=part['parent'];src=np.load(B/f'conforming-common-{mode}1200-diagnostic.npz')['source64'][used];mapped=np.load(B/f'conforming-common-{mode}1200-diagnostic.npz')['mapped64'][used]
r=json.load(open(B/'common-source-partition1200.json'));X0=part['source'][:r['sourceVertices']];new=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()))
@lru_cache(None)
def srcq(i):
 j=int(used[i]);return tuple(Q.from_float(float(c))/S for c in X0[j])if j<len(X0)else tuple(Q(x)for x in new[j-len(X0)])
s=(Path('research')/'pec_three_exact_contact1230.py').read_text();s=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U');exec(compile(s,'exact helper','exec'))
def sep_axes(A,B):
 ea=[sub(A[(i+1)%3],A[i])for i in range(3)];eb=[sub(B[(i+1)%3],B[i])for i in range(3)];na=cross(ea[0],ea[1]);nb=cross(eb[0],eb[1]);axes=[na,nb]+[cross(a,b)for a in ea for b in eb]+[cross(na,a)for a in ea]+[cross(nb,b)for b in eb];out=[]
 for v in axes:
  if not any(v):continue
  aa=[dot(p,v)for p in A];bb=[dot(p,v)for p in B];gap=min(bb)-max(aa)
  if gap<=0:gap=min(aa)-max(bb);v=tuple(-x for x in v)
  if gap>0:
   z=float(norm2(v))**.5;out.append((float(gap)/z,np.array([float(x)/z for x in v])))
 return out
# Barycentric interpolation weights for source vertices on fixed grid.
u0=(src-lo)/h;i=np.floor(u0).astype(int);ok=((i>=0)&(i<n-1)).all(1);j=i[ok];u=u0[ok]-j;o=np.argsort(-u,axis=1);uu=np.take_along_axis(u,o,1);w=np.c_[1-uu[:,0],uu[:,0]-uu[:,1],uu[:,1]-uu[:,2],uu[:,2]];j1=j.copy();j1[np.arange(len(j)),o[:,0]]+=1;j2=j1.copy();j2[np.arange(len(j)),o[:,1]]+=1;I=np.zeros((len(src),4),int);weights=np.zeros((len(src),4));weights[ok]=w
for k,v in enumerate([j,j1,j2,j+1]):I[ok,k]=np.ravel_multi_index(v.T,tuple(n))
root=Path('/tmp/stock-native1100');sr=json.load(open(root/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==angle)
def load(root,r,dtype):
 b=(root/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
rows=[];rhs=[];witness=[];zeroFailures=[]
for k in ['v58Serratus']:
 rr=next(x for x in sr['source']if x['id']==k);stock=load(root,pose['files'][k],'<f4').astype(float)/float(S);rest=load(root/'reference',rr['files']['rest'],'<f4');G=load(root/'reference',rr['files']['faces'],'<u4')
 z=json.loads(gzip.decompress((D/f'low025-{mode}-{k}-witness.json.gz').read_bytes()))
 for r in z['newOrIncreasedChildren']:
  if r['sourceParent']!='separated':continue
  f,j0=r['child'],r['neighborFace'];idx=F[f];Bq=[tuple(Q.from_float(float(x))/S for x in rest[v])for v in G[j0]];Aq=[srcq(int(v))for v in idx];axes=sep_axes(Aq,Bq);assert axes
  # Pick an exact source separating direction minimizing current actual
  # bound violation (not an arbitrary anatomical constraint).
  def score(t):
   g,a=t;limit=float((stock[G[j0]]@a).min())-5e-5;return float((mapped[idx]@a).max())-limit
  gap,axis=min(axes,key=lambda z:(score(z),-z[0]));lim=float((stock[G[j0]]@axis).min())-5e-5
  witness.append({'muscle':k,'child':f,'parent':int(parent[f]),'neighborFace':j0,'sourceGapMm':gap,'initialViolationMm':score((gap,axis)),'axis':axis.tolist()})
  for v in idx:
   coef={};bound=lim-float(mapped[v]@axis)
   if ok[v]:
    for j,w0 in zip(I[v],weights[v]):
     freeid=mp[j]
     if freeid<0:continue
     for k0 in range(3):
      c=int(freeid)*3+k0;coef[c]=coef.get(c,0.)+w0*axis[k0]
   if not coef:
    if bound<0:zeroFailures.append([int(v),bound])
    continue
   rows.append(coef);rhs.append(bound)
print('contact witnesses',len(witness),'constraints',len(rows),'locked infeasibility',zeroFailures,flush=True)
assert not zeroFailures
# Smooth minimum correction using a sparse separable grid stiffness.
coords=np.stack(np.unravel_index(np.arange(N),tuple(n)),1);strides=np.array([n[1]*n[2],n[2],1]);E=[]
for k in range(3):
 i=np.flatnonzero(coords[:,k]<n[k]-1);E.append(np.c_[i,i+strides[k]])
E=np.concatenate(E);L=coo_matrix((np.tile([1.,-1.],len(E)),(np.repeat(np.arange(len(E)),2),E.ravel())),shape=(len(E),N)).tocsr();K=(L.T@L)[free][:,free]+diags(np.full(len(free),.5));fac=splu(K.tocsc())
ri=[];ci=[];va=[]
for i,row in enumerate(rows):
 for k,v in row.items():ri.append(i);ci.append(k);va.append(v)
A=coo_matrix((va,(ri,ci)),shape=(len(rows),3*len(free))).tocsr();At=A.T.toarray().reshape(len(free),3,len(rows));R=fac.solve(At.reshape(len(free),3*len(rows))).reshape(-1,len(rows));Qm=A@R;Qm=(Qm+Qm.T)/2;rhs=np.asarray(rhs)
def dual(z):return .5*z@Qm@z+rhs@z,Qm@z+rhs
sol=minimize(dual,np.zeros(len(rhs)),jac=True,bounds=[(0,None)]*len(rhs),method='L-BFGS-B',options={'maxiter':2000,'ftol':1e-14,'gtol':1e-10,'maxls':50});dv=-(R@sol.x).reshape(-1,3);res=A@dv.ravel()-rhs;Z=flat.copy();Z[free]+=dv;W1=Z.reshape(W.shape);maxres=float(res.max(initial=0))
stem=f'low025-corrected-{mode}1300';out=D/(stem+'.npz')
# Original source raw sampling (full contact mesh evaluated separately).
mm=json.load(open(P/'manifest.json'));rr=mm['files']['sourceFloat32'];x=np.fromfile(P/rr['file'],rr['dtype']).reshape(rr['shape']).astype(float)/float(S)
t=(x-lo)/h;i=np.floor(t).astype(int);inside=((i>=0)&(i<n-1)).all(1);j=i[inside];u=t[inside]-j;o=np.argsort(-u,axis=1);uu=np.take_along_axis(u,o,1);w=np.c_[1-uu[:,0],uu[:,0]-uu[:,1],uu[:,1]-uu[:,2],uu[:,2]];j1=j.copy();j1[np.arange(len(j)),o[:,0]]+=1;j2=j1.copy();j2[np.arange(len(j)),o[:,1]]+=1;v=np.stack([W1[a[:,0],a[:,1],a[:,2]]for a in [j,j1,j2,j+1]],1);Y=x.copy();Y[inside]=np.einsum('ij,ijk->ik',w,v);raw=(Y*float(S)).astype('<f4')
pins=np.fromfile(P/mm['files']['sourceIndex']['file'],'<u4')[np.fromfile(P/mm['files']['pins']['file'],'<u4')];owners=np.fromfile(P/mm['files']['owners']['file'],'<u4');sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);assert np.array_equal(raw[pins[sel]],g['position'][pins[sel]])
np.savez_compressed(out,origin=lo,step=h,mapped=W1,sourceShape=n,position=raw,sourceSHA=g['sourceSHA']);(D/(stem+'.f32')).write_bytes(raw.tobytes())
res={'scope':__doc__,'mode':mode,'angle':angle,'priorGridSHA':H(W.tobytes()),'gridSHA':H(W1.tobytes()),'maxCorrectionMm':float(np.linalg.norm(dv,axis=1).max()),'constraintCount':len(rows),'witnessCount':len(witness),'excludedOutsideGridTrapLowerParentPairs':6,'maxLinearViolationMm':maxres,'solverSuccess':bool(sol.success),'solverMessage':str(sol.message),'targetedWitnesses':witness,'ownerExact':True,'releaseReady':False};(D/(stem+'.json')).write_text(json.dumps(res,indent=2));print({k:v for k,v in res.items()if k!='targetedWitnesses'},flush=True)
