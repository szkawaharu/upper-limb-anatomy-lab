"""Independent finite F32 output-state enumeration for only remaining free
edge/face uncertainty from continuous interval audit. Enumerate every affine
coordinate midpoint rounding event and every simultaneous/overlapping
event combination within conservative binary64 arithmetic timing reserve.
No claim for alternative runtime interpolation, pins, contact, or release."""
import hashlib,json,itertools,numpy as np
from pathlib import Path
from fractions import Fraction
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1)
D=Path('../../work0600/stage/research/20261230-0600');prev=json.load(open(D/'guard-final-absolute-interval0600.json'));p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');c=D/'absolute-contact-guard-final0600.npz';sha=hashlib.file_digest(open(c,'rb'),'sha256').hexdigest();assert sha==prev['candidateSHA']
z=np.load(c);A=z['angles'];X=p['rest'];F=p['sourceFaces'];C=p['classes'];B=p['nodesWorldFloat32'];B[:,z['index']]=z['position'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);eps=np.finfo(np.float64).eps
def norm2(v):return sum(x*x for x in v)
def minus(a,b):return [x-y for x,y in zip(a,b)]
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def exact_squared(q,r,face):
 a=[[Fraction(float(y))for y in x]for x in q];b=[[Fraction(float(y))for y in x]for x in r];ss=Fraction(S)
 u=minus(a[1],a[0]);v=minus(b[1],b[0])
 if face:u=cross(u,minus(a[2],a[0]));v=cross(v,minus(b[2],b[0]))
 return norm2(u)/(norm2(v)*ss**(4 if face else 2))
def states(x0,x1):
 x0=x0.ravel();x1=x1.ravel();i0=x0.view(np.int32).astype(np.int64);i1=x1.view(np.int32).astype(np.int64)
 assert np.all(np.signbit(x0)==np.signbit(x1))and np.all(np.isfinite(x0))and np.all(np.isfinite(x1))
 ev=[]
 for j,(a,b)in enumerate(zip(i0,i1)):
  if a==b:continue
  step=1 if b>a else -1;codes=np.arange(a+step,b+step,step,dtype=np.int32);val=codes.view(np.float32).astype(float);pr=np.r_[float(x0[j]),val[:-1]];den=float(x1[j])-float(x0[j]);t=((pr+val)*.5-float(x0[j]))/den
  # Weighted double chord, subtraction/product/add rounding, plus t division.
  # Reserve 32 binary64 eps*(|a|+|b|)/|b-a| and 32 eps in normalized t.
  pad=32*eps*(abs(float(x0[j]))+abs(float(x1[j])))/abs(den)+32*eps
  assert np.all(np.diff(t)>2*pad)and t.min()>pad and t.max()<1-pad
  ev.extend((float(k),float(k-pad),float(k+pad),j,float(v))for k,v in zip(t,val))
 ev.sort(key=lambda k:k[1]);groups=[]
 for row in ev:
  if groups and row[1]<=groups[-1][0]:groups[-1][0]=max(groups[-1][0],row[2]);groups[-1][1].append(row)
  else:groups.append([row[2],[row]])
 v=x0.astype(float);vv=[v.copy()];multi=0;maxgroup=0
 for end,g in groups:
  ids=[e[3]for e in g];assert len(ids)==len(set(ids)),(end,ids);maxgroup=max(maxgroup,len(ids))
  if len(g)>1:
   multi+=1
   for mask in range(1,(1<<len(g))-1):
    w=v.copy()
    for k,e in enumerate(g):
     if mask>>k&1:w[e[3]]=e[4]
    vv.append(w)
  for e in g:v[e[3]]=e[4]
  vv.append(v.copy())
 assert np.array_equal(v,x1);return np.asarray(vv).reshape(-1,len(v)//3,3),len(ev),multi,maxgroup
rows=[]
for j,row in enumerate(prev['rows']):
 for typ,arr in [('edge',E),('face',F)]:
  for k in row[typ]['unresolvedIds']:
   a=arr[k];assert not C[a].any();q,events,multi,mx=states(B[j,a],B[j+1,a])
   x=q/S;v=X[a];w=x[:,1]-x[:,0];r=v[1]-v[0];face=typ=='face'
   if face:w=np.cross(w,x[:,2]-x[:,0]);r=np.cross(r,v[2]-v[0])
   ratios=N(w)/N(r);lo=float(ratios.min());hi=float(ratios.max());# verify exact extrema and any near-boundary states
   cand=np.unique(np.r_[ratios.argmin(),ratios.argmax(),np.flatnonzero((ratios<.500000001)|(ratios>1.999999999))])
   bad=[];exactlo=10.;exacthi=0.
   for ell in cand:
    ss=exact_squared(q[ell],v,face);ex=float(ss)**.5;exactlo=min(exactlo,ex);exacthi=max(exacthi,ex)
    if ss<Fraction(1,4)or ss>4:bad.append({'state':int(ell),'ratio':ex,'positionsWorld':q[ell].tolist()})
   rows.append({'start':row['start'],'end':row['end'],'kind':typ,'id':k,'vertices':a.tolist(),'events':events,'states':len(q),'overlappingEventGroups':multi,'maxEventGroup':mx,'minRatio':lo,'maxRatio':hi,'exactProofCheckedStates':len(cand),'exactMinChecked':exactlo,'exactMaxChecked':exacthi,'violations':bad})
   if bad:print('violation',row['start'],typ,k,len(bad),lo,hi,flush=True)
res={'scope':__doc__,'candidateSHA':sha,'previousUnresolvedInstances':sum(len(r[t]['unresolvedIds'])for r in prev['rows']for t in ['edge','face']),'rows':rows,'releaseReady':False}
res['summary']={'testedInstances':len(rows),'coordinateEvents':sum(r['events']for r in rows),'outputStates':sum(r['states']for r in rows),'overlappingGroups':sum(r['overlappingEventGroups']for r in rows),'exactCheckedStates':sum(r['exactProofCheckedStates']for r in rows),'violatingInstances':sum(bool(r['violations'])for r in rows),'violatingStates':sum(len(r['violations'])for r in rows),'minimumRatio':min(r['minRatio']for r in rows),'maximumRatio':max(r['maxRatio']for r in rows)}
(D/'guard-final-f32-events0600.json').write_text(json.dumps(res,indent=2));print(res['summary'],flush=True)
