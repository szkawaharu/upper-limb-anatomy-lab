"""Independent rest-volume verification and quality-preserving local
retriangulation of candidate. No original vertex coordinates or attachments move.
Every accepted flip must be a convex exact-volume replacement with same boundary."""
from pathlib import Path as P
from fractions import Fraction as Q
import numpy as np,json,hashlib,itertools,collections
O=P('test-results/v077-union-local-quality1430');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
q0=np.load(next(P('/tmp/cell').rglob('verifiedHolesQuality-cell-diagnostic.npz')))
f=next(P('/tmp/flip').rglob('2to3-150925.npz'));assert H(f.read_bytes())=='b87ad4cd58e1b46fa8ff339d81f45786109043e93f697d13b5c810541bd05974'
q=np.load(f);W=q['nodesMm'];E=q['elements'];src=q['sourceVertexIndices'];F=q['originalFaces'];reg=q['region'];par=q['parentFace'];pins=q['originalPinIndices'];V=W[src];oldE=q0['elements'][q0['keepCandidate']]
assert np.array_equal(W,q0['nodesMm']) and np.array_equal(src,q0['sourceVertexIndices']) and np.array_equal(F,q0['originalFaces']) and np.array_equal(pins,q0['originalPinIndices'])
def faceRows(t):
 return np.sort(np.asarray(t,int)[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1)
def boundary(t):
 a,c=np.unique(faceRows(t),axis=0,return_counts=True);return set(map(tuple,a[c==1])),int((c>2).sum())
def volcond(t):
 X=W[np.sort(np.asarray(t,int),axis=1)];vol=[];cond=[]
 # Condition number of the edge matrix depends on corner choice, so use
 # the worst of all four anchors, not the incidental tetra row ordering.
 for j in range(4):
  cs=[k for k in range(4)if k!=j];m=np.stack([X[:,k]-X[:,j]for k in cs],axis=2);vol.append(abs(np.linalg.det(m))/6);cond.append(np.linalg.cond(m))
 return np.min(vol,axis=0),np.max(cond,axis=0)
def qr(x):return tuple(Q(float(v))for v in x)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,k):return tuple(x*k for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
cache={}
def pt(i):
 i=int(i)
 if i not in cache:cache[i]=qr(W[i])
 return cache[i]
def det(t):
 a,b,c,d=[pt(x)for x in t];return dot(sub(b,a),cross(sub(c,a),sub(d,a)))
def crosses(shared,d,e):
 a,b,c=[pt(i)for i in shared];p,r=pt(d),pt(e);n=cross(sub(b,a),sub(c,a));dd=dot(n,sub(p,a));de=dot(n,sub(r,a))
 if dd*de>=0:return False
 t=dd/(dd-de);x=add(p,mul(sub(r,p),t));den=dot(n,n)
 if den==0:return False
 b1=dot(cross(sub(x,a),sub(c,a)),n)/den;b2=dot(cross(sub(b,a),sub(x,a)),n)/den;b0=1-b1-b2
 return bool(0<t<1 and min(b0,b1,b2)>0)
def sorttet(t):return tuple(sorted(map(int,t)))
def fset(t):return {tuple(sorted(map(int,f)))for f in itertools.combinations(t,3)}
oldB,oldNC=boundary(oldE);B,NC=boundary(E);assert B==oldB and oldNC==NC==0
removed=sorted(set(map(sorttet,oldE))-set(map(sorttet,E)));added=sorted(set(map(sorttet,E))-set(map(sorttet,oldE)))
assert len(removed)==2 and len(added)==3
assert sum(abs(det(t))for t in removed)==sum(abs(det(t))for t in added)
tri=V[F]
def winding(p):
 a,b,c=(tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
bary=np.vstack([np.full(4,.25),.15+.4*np.eye(4)])
def winds(t):
 p=np.einsum('ij,njk->nik',bary,W[np.asarray(t,int)]).reshape(-1,3);return np.array([winding(x)for x in p]).reshape(-1,5)
w=winds(added);v,c=volcond(E)
first={'removed':removed,'added':added,'addedWinding':w.tolist(),'allNewSamplesSolid':bool((np.abs(w-1)<1e-5).all()),'bestRestMinVolume':float(v.min()),'countTooSmall':int((v<=1e-12).sum()),'conditionAbove1e4':int((c>1e4).sum()),'conditionMetric':'worst of four anchors; invariant to vertex order','boundaryExact':True,'allFixedAndSourceUsed':bool(np.isin(np.r_[pins,src],np.unique(E)).all())}
print('INDEPENDENT_FLIP',json.dumps(first),flush=True)
if not first['allNewSamplesSolid']:
 (O/'receipt.json').write_text(json.dumps({'first':first,'releaseReady':False},indent=2));raise SystemExit(0)
# Dynamic exact adjacency only; arbitrary labels preserved via unchanged source
# face arrays. Use local topology improvement without moving source or free nodes.
T={i:sorttet(t)for i,t in enumerate(E)};metrics={i:(float(v[i]),float(c[i]))for i in range(len(E))}
FA=collections.defaultdict(set);VA=collections.defaultdict(set)
def insert(i,t):
 T[i]=t
 for f in fset(t):FA[f].add(i)
 for j in t:VA[j].add(i)
def delete(i):
 t=T.pop(i);metrics.pop(i,None)
 for f in fset(t):
  FA[f].discard(i)
  if not FA[f]:FA.pop(f,None)
 for j in t:VA[j].discard(i)
for i,t in list(T.items()):insert(i,t)
nextID=len(T);protected=set(map(tuple,np.sort(src[F],axis=1)))
def candidates(i):
 cell=T[i]
 for face in fset(cell):
  ns=FA[face]
  if len(ns)!=2:continue
  j=next(x for x in ns if x!=i);d=next(x for x in cell if x not in face);e=next(x for x in T[j]if x not in face)
  a,b,c=face
  if d!=e and crosses(face,d,e):yield ('2to3',[i,j],[(d,e,a,b),(d,e,b,c),(d,e,c,a)])
 for d,e in itertools.combinations(cell,2):
  ns=VA[d]&VA[e]
  if len(ns)!=3:continue
  rim=sorted(set(itertools.chain.from_iterable(T[j]for j in ns))-{d,e})
  if len(rim)!=3:continue
  if crosses(rim,d,e):yield ('3to2',list(ns),[tuple(rim)+(d,),tuple(rim)+(e,)])
def evaluate(ids,new):
 old=[T[i]for i in ids];new=[sorttet(t)for t in new]
 if len(set(new))!=len(new)or set(itertools.chain.from_iterable(old))!=set(itertools.chain.from_iterable(new)):return None
 ob,oc=boundary(old);nb,nc=boundary(new)
 if ob!=nb or oc or nc:return None
 if sum(abs(det(t))for t in old)!=sum(abs(det(t))for t in new):return None
 vv,cc=volcond(new);oldv=np.array([metrics[i][0]for i in ids]);oldc=np.array([metrics[i][1]for i in ids]);oldbad=int((oldc>1e4).sum());newbad=int((cc>1e4).sum())
 # Existing accepted quality criteria are unchanged. Each replacement must
 # strictly reduce the bad count or (same count) improve local max condition,
 # and never create a tiny material element.
 if not (vv>1e-12).all() or newbad>oldbad or not cc.max()<oldc.max():return None
 if newbad==oldbad and cc.max()>oldc.max()*.90:return None
 return {'oldBad':oldbad,'newBad':newbad,'oldWorst':float(oldc.max()),'newWorst':float(cc.max()),'newMin':float(vv.min()),'vols':vv,'conds':cc,'new':new}
changes=[]
for epoch in range(4):
 bad=sorted((i for i in metrics if metrics[i][1]>1e4),key=lambda i:-metrics[i][1]);n0=len(bad)
 for i in bad:
  if i not in T or metrics[i][1]<=1e4:continue
  good=[]
  for label,ids,new in candidates(i):
   r=evaluate(ids,new)
   if r:good.append((r['oldBad']-r['newBad'],1-r['newWorst']/r['oldWorst'],label,ids,r))
  if not good:continue
  _,_,label,ids,r=max(good,key=lambda z:z[:2])
  # Independent physical-domain sampling for every accepted candidate cell.
  ww=winds(r['new'])
  if not (np.abs(ww-1)<1e-5).all():continue
  for j in ids:delete(j)
  for j,t in enumerate(r['new']):
   insert(nextID,t);metrics[nextID]=(float(r['vols'][j]),float(r['conds'][j]));nextID+=1
  changes.append({'epoch':epoch,'kind':label,'old':ids,'oldBad':r['oldBad'],'newBad':r['newBad'],'oldWorst':r['oldWorst'],'newWorst':r['newWorst'],'newMin':r['newMin'],'newSolidSamples':int(ww.size)})
 n1=sum(x[1]>1e4 for x in metrics.values());print('QUALITY_EPOCH',json.dumps({'epoch':epoch,'startBad':n0,'endBad':n1,'flips':len(changes)}),flush=True)
 if n1==n0:break
new=np.array(list(T.values()),int);B1,NC1=boundary(new);assert B1==B and NC1==0
vv,cc=volcond(new);used=np.unique(new);assert np.isin(np.r_[src,pins],used).all()
assert (vv>1e-12).all();assert int((cc>1e4).sum())==sum(x[1]>1e4 for x in metrics.values())
out={'first':first,'changes':changes,'summary':{'flips':len(changes),'beforeBad':int((c>1e4).sum()),'afterBad':int((cc>1e4).sum()),'minimumRestVolume':float(vv.min()),'maxCondition':float(cc.max()),'boundaryExact':True,'allSourceAndFixedUsed':True,'volumeDifferenceMm3':float(vv.sum()-v.sum()),'sourcePositionsExact':True},'releaseReady':False}
f=O/'quality-local-candidate.npz';np.savez_compressed(f,nodesMm=W,elements=new,sourceVertexIndices=src,originalFaces=F,region=reg,parentFace=par,originalPinIndices=pins);out['candidateSha']=H(f.read_bytes())
print('QUALITY_FINAL',json.dumps(out['summary']),flush=True);(O/'receipt.json').write_text(json.dumps(out,indent=2))
