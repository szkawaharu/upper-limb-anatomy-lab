"""Research-only improve poor rest material elements by moving free interior
nodes only. Boundary source and virtual surface vertices plus all fixed points
are locked. Exact local volume equivalence and positive elements required."""
from pathlib import Path as P
import numpy as np,json,hashlib,collections,itertools
from fractions import Fraction as Q
from scipy.optimize import linprog
O=P('test-results/v077-union-interior-quality1430');O.mkdir(parents=True,exist_ok=True)
D=next(x.parent for x in P('/tmp/quality').rglob('receipt.json'));r=json.load(open(D/'receipt.json'));f=D/'quality-local-candidate.npz';H=lambda b:hashlib.sha256(b).hexdigest();assert H(f.read_bytes())==r['candidateSha']
q=np.load(f);W=q['nodesMm'].copy();origW=W.copy();E=q['elements'];src=q['sourceVertexIndices'];F=q['originalFaces'];reg=q['region'];par=q['parentFace'];pins=q['originalPinIndices'];V=W[src].copy()
allFaces=np.sort(E[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);u,c=np.unique(allFaces,axis=0,return_counts=True);B=u[c==1];assert c.max()<=2
boundary=np.unique(B);locked=np.union1d(boundary,pins);free=np.ones(len(W),bool);free[locked]=False
def metrics(X,t):
 A=X[np.sort(np.asarray(t,int),axis=1)];vol=[];cond=[]
 for j in range(4):
  cols=[k for k in range(4)if k!=j];m=np.stack([A[:,k]-A[:,j]for k in cols],axis=2);vol.append(abs(np.linalg.det(m))/6);cond.append(np.linalg.cond(m))
 return np.min(vol,axis=0),np.max(cond,axis=0)
vv,cc=metrics(W,E);assert (vv>1e-12).all()
bad=np.flatnonzero(cc>1e4);nfree=free[E[bad]].sum(1);print('INTERIOR_QUALITY_CAUSE',json.dumps({'elements':len(E),'bad':len(bad),'badByFreeInteriorCount':{str(i):int((nfree==i).sum())for i in range(5)},'maximumCondition':float(cc.max()),'boundaryNodes':len(boundary),'fixedNodes':len(pins),'freeInterior':int(free.sum()),'badVolumeMm3':float(vv[bad].sum())}),flush=True)
VA=collections.defaultdict(list)
for i,t in enumerate(E):
 for j in t:
  if free[j]:VA[int(j)].append(i)
tri=V[F]
def winding(p):
 a,b,c=(tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
def qr(x):return tuple(Q(float(v))for v in x)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def det(X,t):
 a,b,c,d=map(qr,X[t]);return dot(sub(b,a),cross(sub(c,a),sub(d,a)))
def signed(X,t):
 A=X[t];m=np.stack([A[:,i]-A[:,0]for i in [1,2,3]],axis=2);return np.linalg.det(m)
def tryVertex(j):
 ids=np.array(VA[j],int);tet=E[ids];old=W[j].copy();others=np.array([[x for x in t if x!=j]for t in tet],int)
 P=W[others];a=P[:,0];b=P[:,1];c=P[:,2];n=np.cross(b-a,c-a);nl=np.linalg.norm(n,axis=1);assert (nl>0).all();n=n/nl[:,None];sg=np.sign(np.einsum('ij,ij->i',old-a,n));assert (sg!=0).all();n=n*sg[:,None]
 scale=np.maximum(np.max(np.linalg.norm(P[:,[1,2,0]]-P[:,[0,1,2]],axis=2),axis=1),1e-12)
 # Half-space inward distance / opposite-face edge scale.
 nb=np.unique(others);radius=min(2.,.5*float(np.median(np.linalg.norm(W[nb]-old,axis=1))));assert radius>0
 # Optimize dimensionless minimal normalized height using local coordinates
 # centered at the original point to reduce cancellation near tiny features.
 RHS=np.einsum('ij,ij->i',old-a,n)
 lp=linprog([0,0,0,-1],A_ub=np.c_[-n,scale],b_ub=RHS,bounds=[(-radius,radius)]*3+[(0,None)],method='highs')
 goals=[]
 if lp.success:goals.append(('chebyshev',old+lp.x[:3]))
 goals.append(('neighborMean',W[nb].mean(0)))
 scores=[];v0=vv[ids];c0=cc[ids];oldbad=int((c0>1e4).sum());oldmax=float(c0.max());sign0=np.sign(signed(W,tet))
 for name,target in goals:
  d=target-old;d=d/max(1.,np.linalg.norm(d)/radius)
  for alpha in [.125,.25,.5,.75,1.]:
   p=old+d*alpha
   if np.array_equal(p,old):continue
   W[j]=p
   vn,cn=metrics(W,tet);sgn=np.sign(signed(W,tet));newbad=int((cn>1e4).sum())
   if np.array_equal(sign0,sgn)and(vn>1e-12).all()and newbad<=oldbad and cn.max()<oldmax and (newbad<oldbad or cn.max()<.9*oldmax):
    scores.append((oldbad-newbad,1-cn.max()/oldmax,name,alpha,p.copy(),vn.copy(),cn.copy()))
   W[j]=old
 for rec in sorted(scores,key=lambda x:x[:2],reverse=True):
  _,_,name,alpha,p,vn,cn=rec
  # Every incident tetra must preserve exact orientation and exact local
  # volume sum. These are exact rational computations on the saved doubles.
  exactOld=[det(W,t)for t in tet];W[j]=p;exactNew=[det(W,t)for t in tet]
  if not all(a*b>0 for a,b in zip(exactOld,exactNew))or sum(abs(x)for x in exactOld)!=sum(abs(x)for x in exactNew):
   W[j]=old;continue
  # Interior domain witness, not exhaustive proof: all changed cell centroids
  # must be inside the original surface winding.
  w=np.array([winding(x)for x in W[tet].mean(1)])
  if not (np.abs(w-1)<1e-5).all():W[j]=old;continue
  vv[ids]=vn;cc[ids]=cn
  return {'node':int(j),'starTets':len(ids),'oldBad':oldbad,'newBad':int((cn>1e4).sum()),'oldWorst':oldmax,'newWorst':float(cn.max()),'moveMm':float(np.linalg.norm(p-old)),'method':name,'alpha':alpha,'maxWindingError':float(abs(w-1).max())}
 return None
moves=[]
for epoch in range(3):
 bad=np.flatnonzero(cc>1e4);n0=len(bad);nodes=np.unique(E[bad][free[E[bad]]]);nodes=sorted(nodes,key=lambda j:-max(cc[VA[int(j)]]))
 for j in nodes:
  if not (cc[VA[int(j)]]>1e4).any():continue
  rec=tryVertex(int(j))
  if rec:moves.append({'epoch':epoch,**rec});print('INTERIOR_QUALITY_MOVE',json.dumps(moves[-1]),flush=True)
 n1=int((cc>1e4).sum());print('INTERIOR_QUALITY_EPOCH',json.dumps({'epoch':epoch,'startBad':n0,'endBad':n1,'acceptedMoves':len(moves)}),flush=True)
 if n1==n0:break
v1,c1=metrics(W,E);assert int((c1>1e4).sum())==int((cc>1e4).sum())and (v1>1e-12).all()and np.array_equal(W[locked],origW[locked])
bad1=np.flatnonzero(c1>1e4);remaining=free[E[bad1]].sum(1)
out={'moves':moves,'summary':{'badBefore':r['summary']['afterBad'],'badAfter':len(bad1),'remainingByFreeCount':{str(i):int((remaining==i).sum())for i in range(5)},'movedNodes':int(np.any(W!=origW,axis=1).sum()),'maxMoveMm':float(np.linalg.norm(W-origW,axis=1).max()),'allSourceBoundaryFixedExact':True,'allFixedExact':True,'minVolume':float(v1.min()),'maxCondition':float(c1.max()),'volumeDifferenceMm3':float(v1.sum()-metrics(origW,E)[0].sum())},'releaseReady':False}
f=O/'interior-quality-candidate.npz';np.savez_compressed(f,nodesMm=W,elements=E,sourceVertexIndices=src,originalFaces=F,region=reg,parentFace=par,originalPinIndices=pins);out['candidateSha']=H(f.read_bytes())
print('INTERIOR_QUALITY_FINAL',json.dumps(out['summary']),flush=True);(O/'receipt.json').write_text(json.dumps(out,indent=2))
