"""Separate same-body 135-degree prior/freezepatch two deltoids and now
source-exact lower trapezius comparison. Both deltoid meshes use original
closed exact material, not stock open welded mesh; preserve true owners.
Compare exact existing parent pairs and corresponding signed depths in
BOTH directions. Existing contacts are not anatomical certification."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,sys,importlib.util,time
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
G=Path('../grid0330');D=Path('../grid1400');O=G/'deltoid-lower-coupled';O.mkdir(exist_ok=True);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
tags=['direct-broad-normal0000','deltoid-scapula-gap-freeze0200'];ks=['v60DeltMid','v60DeltPost','v59TrapLower'];data={}
def check(p,t,hs,d=3):
 b=p.read_bytes();assert H(b)==hs;return np.frombuffer(b,t).reshape(-1,d)
for k in ks:
 for i,t in enumerate(tags):
  if k=='v59TrapLower':P=D/'lower-scapula-gap-a0200-part';q=json.load(open(P/'receipt.json'));pfx='lower';srcHash=q['sourceAtlasSHA'];sourceUnits='atlas'
  else:P=D/(t+'-parts');r=json.load(open(P/'receipt.json'));assert r['allShapeAndOwnersPassed'];q=next(v for v in r['rows']if v['id']==k);pfx=k;srcHash=q['sourceWorldOrMmSHA'];sourceUnits=q['sourceUnits']
  def p(n):return P/(pfx+'-'+n+'.bin')
  x=check(p('decoded'),'<f8',q['decodedSHA']);f=check(p('faces'),'<u4',q['facesSHA']);pa=check(p('parents'),'<u4',q['parentSHA'],1).ravel();X=check(p('source-original'),'<f8',srcHash);F=check(p('source-faces'),'<u4',q['sourceFacesSHA'])
  E=np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,count=np.unique(E,axis=0,return_counts=True);assert np.all(count==2),(k,t)
  data[k,i]=(p('decoded'),p('faces'),x,f,pa,X,F,sourceUnits)
  if i:assert np.array_equal(f,data[k,0][3]) and np.array_equal(pa,data[k,0][4]) and np.array_equal(X,data[k,0][5]) and np.array_equal(F,data[k,0][6])
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def rawpoint(v,units):
 a,b,c=[Q.from_float(float(x))for x in v];c0=Q(111,20000)
 if units=='atlas':return (-(a+14)*c0,Q(17,10)+(c-1341)*c0,(b+72)*c0+Q(2,25))
 if units=='mm':return (a*c0,b*c0,c*c0)
 return (a,b,c)
def pairs(k,l,i):
 xp,xf,Y,F,pa,X,F0,ux=data[k,i];yp,yf,V,I,pb,U,I0,uy=data[l,i];p=O/f'{k}-{l}-{i}.u32';r=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f641600',str(xp),str(xf),str(yp),str(yf),str(p)],text=True));q=np.fromfile(p,'<u4').reshape(-1,2);assert len(q)==r['exactCandidates'];allp=set();separate=set();un=0
 @lru_cache(None)
 def a(j):return tuple(Q.from_float(float(k))for k in Y[j])
 @lru_cache(None)
 def b(j):return tuple(Q.from_float(float(k))for k in V[j])
 @lru_cache(None)
 def orig(j,k):return classifyQ([rawpoint(X[u],ux)for u in F0[j]],[rawpoint(U[u],uy)for u in I0[k]])[0]
 for u,v in q:
  u,v=int(u),int(v);c,_=classifyQ([a(int(j))for j in F[u]],[b(int(j))for j in I[v]])
  if c=='degenerate':un+=1
  elif c!='separated':
   k0,l0=int(pa[u]),int(pb[v]);allp.add((k0,l0));o=orig(k0,l0)
   if o=='separated':separate.add((k0,l0))
   elif o=='degenerate':un+=1
 return allp,separate,un
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def sample(A,B,F,V,W):
 lo=np.minimum(V.min(0),W.min(0))-.25;hi=np.maximum(V.max(0),W.max(0))+.25
 ia=np.flatnonzero((((np.minimum(A[F].min(1),B[F].min(1))<=hi)&(np.maximum(A[F].max(1),B[F].max(1))>=lo)).all(1)))
 if not len(ia):return np.empty((0,3)),np.empty((0,3))
 I=np.unique(F[ia]);E=np.unique(np.sort(F[ia][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda x:np.vstack([x[I],x[E].mean(1),x[F[ia]].mean(1)]);a=sample(A);b=sample(B);m=((a>=lo)&(a<=hi)).all(1)|((b>=lo)&(b<=hi)).all(1);return a[m],b[m]
def reciprocal(query,target):
 A,F=data[query,0][2:4];B,J=data[query,1][2:4];V,K=data[target,0][2:4];W,L=data[target,1][2:4];assert np.array_equal(F,J)and np.array_equal(K,L);A,B,V,W=[x/S for x in [A,B,V,W]];Q0,Q1=sample(A,B,F,V,W)
 with nd.Mesh(V,K)as m:d0,_,_,f0,_=m.query(Q0,threads=4)
 with nd.Mesh(W,L)as m:d1,_,_,f1,_=m.query(Q1,threads=4)
 x=np.maximum(-d0,0);y=np.maximum(-d1,0);bad=y>np.maximum(x,.005)+1e-6;un=((f0!=0)&(abs(d0)>1e-6))|((f1!=0)&(abs(d1)>1e-6))
 return dict(query=query,target=target,points=len(x),beforeAdverse=int((x>.005).sum()),afterAdverse=int((y>.005).sum()),worsened=int(bad.sum()),newlyInside=int(((y>.005)&(x<=.005)).sum()),uncertain=int(un.sum()),maxBeforeMm=float(x.max(initial=0)),maxAfterMm=float(y.max(initial=0)),maxWorseningMm=float((y-np.maximum(x,.005)).max(initial=0)))
rows=[]
for k,l in [(ks[0],ks[2]),(ks[1],ks[2]),(ks[0],ks[1])]:
 a,b,u=pairs(k,l,0);c,d,v=pairs(k,l,1);row=dict(pair=[k,l],allParentBefore=len(a),allParentAfter=len(c),allAdded=sorted(c-a),allRemoved=sorted(a-c),sourceSeparatedBefore=len(b),sourceSeparatedAfter=len(d),separatedAdded=sorted(d-b),separatedRemoved=sorted(b-d),unresolved=u+v,reciprocal=[])
 for q,t in [(k,l),(l,k)]:row['reciprocal'].append(reciprocal(q,t))
 rows.append(row);print(row,flush=True)
out=dict(scope=__doc__,candidate=tags[1],lower='lower-scapula-gap-a0200',rows=rows,releaseReady=False,seconds=time.time()-ts);(G/'deltoid-lower-coupled-audit0330.json').write_text(json.dumps(out,indent=2))
