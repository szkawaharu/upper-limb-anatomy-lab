"""Full same-pose reciprocal point depths for the separate freeze deltoid
candidate. Fixed actual stock neighbors are ONLY vertex/edge/centroid
queries against closed raw deltoid. Moving deltoid points are also compared
against source-exact closed upper/middle/lower charts. No stock target
sign assumption and no clinical/release claim."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,time
G=Path('../grid0400');D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;ts=time.time()
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
tags=['direct-broad-normal0000','deltoid-humerus-clearance-b0400'];ks=['v60DeltMid','v60DeltPost'];K={}
def read(p,t,sha):
 b=Path(p).read_bytes();assert H(b)==sha;return np.frombuffer(b,t).reshape(-1,3)
for k in ks:
 A=[]
 for t in tags:
  P=D/(t+'-parts');q=next(v for v in json.load(open(P/'receipt.json'))['rows']if v['id']==k)
  A.append((read(P/f'{k}-decoded.bin','<f8',q['decodedSHA'])/S,read(P/f'{k}-faces.bin','<u4',q['facesSHA'])))
 assert np.array_equal(A[0][1],A[1][1]);K[k]=A
fixed={}
for n in json.load(open('../grid0130/deltoid-gap-neighbors0130.json'))['neighbors']:
 k=n['muscle']
 if k in ks or k=='v59TrapLower':continue
 f=n['files'];fixed[k]=(read(f['positions']['path'],f['positions']['dtype'],f['positions']['hash']).astype(float)/S,read(f['faces']['path'],'<u4',f['faces']['hash']))
P=D/'lower-scapula-gap-a0200-part';q=json.load(open(P/'receipt.json'));fixed['v59TrapLower']=(read(P/'lower-decoded.bin','<f8',q['decodedSHA'])/S,read(P/'lower-faces.bin','<u4',q['facesSHA']))
assert len(fixed)==15
def sample(A,B,F,V,W):
 lo=np.minimum(V.min(0),W.min(0))-.25;hi=np.maximum(V.max(0),W.max(0))+.25;ia=np.flatnonzero((((np.minimum(A[F].min(1),B[F].min(1))<=hi)&(np.maximum(A[F].max(1),B[F].max(1))>=lo)).all(1)))
 if not len(ia):return np.empty((0,3)),np.empty((0,3))
 I=np.unique(F[ia]);E=np.unique(np.sort(F[ia][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda x:np.vstack([x[I],x[E].mean(1),x[F[ia]].mean(1)]);a=sample(A);b=sample(B);m=((a>=lo)&(a<=hi)).all(1)|((b>=lo)&(b<=hi)).all(1);return a[m],b[m]
def cmp(m0,m1,Q0,Q1,k,l):
 if not len(Q0):return dict(query=k,target=l,points=0,beforeAdverse=0,afterAdverse=0,worsened=0,newlyInside=0,uncertain=0)
 d0,_,_,f0,_=m0.query(Q0,threads=4);d1,_,_,f1,_=m1.query(Q1,threads=4);x=np.maximum(-d0,0);y=np.maximum(-d1,0);bad=y>np.maximum(x,.005)+1e-6;un=((f0!=0)&(abs(d0)>1e-6))|((f1!=0)&(abs(d1)>1e-6))
 return dict(query=k,target=l,points=len(x),beforeAdverse=int((x>.005).sum()),afterAdverse=int((y>.005).sum()),worsened=int(bad.sum()),newlyInside=int(((y>.005)&(x<=.005)).sum()),uncertain=int(un.sum()),maxBeforeMm=float(x.max(initial=0)),maxAfterMm=float(y.max(initial=0)),maxWorseningMm=float((y-np.maximum(x,.005)).max(initial=0)))
rows=[]
for k in ks:
 (V,F),(W,_) = K[k]
 with nd.Mesh(V,F)as m0,nd.Mesh(W,F)as m1:
  for l,(A,I) in fixed.items():
   Q0,Q1=sample(A,A,I,V,W);row=cmp(m0,m1,Q0,Q1,l,k);rows.append(row);print(row,flush=True)
  l=next(l for l in ks if l!=k);(A,I),(B,_) = K[l];Q0,Q1=sample(A,B,I,V,W);row=cmp(m0,m1,Q0,Q1,l,k);rows.append(row);print(row,flush=True)
 for l in ['v59TrapUpper','v59TrapMiddle','v59TrapLower']:
  A,I=fixed[l]
  E=np.sort(I[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,c=np.unique(E,axis=0,return_counts=True);assert np.all(c==2),(l,'not closed')
  Q0,Q1=sample(V,W,F,A,A)
  with nd.Mesh(A,I)as m:row=cmp(m,m,Q0,Q1,k,l)
  rows.append(row);print(row,flush=True)
q=dict(scope=__doc__,candidate=tags[1],rows=rows,totals={k:sum(v[k]for v in rows)for k in ['points','beforeAdverse','afterAdverse','worsened','newlyInside','uncertain']},seconds=time.time()-ts,releaseReady=False);(G/'deltoid-humerus-clearance-b-whole-reciprocal0400.json').write_text(json.dumps(q,indent=2));print(q['totals'])
