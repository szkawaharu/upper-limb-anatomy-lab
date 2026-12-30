"""Local exact topology search for contact-safe candidate's one dimensional
increase witness, without moving any source or actual coordinate. Search
only valid constrained triangulations of its two old-child groups, retain
shape bounds, then independent whole audit required."""
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict,Counter,deque
from functools import lru_cache
import json,gzip,numpy as np,hashlib,shutil
D=Path('work0430/results');tag='contactsafeq';newtag='contactsafeqguard';r=json.load(open(D/f'{tag}-geometry0430.json'));j=json.load(open(D/f'exact-{tag}-inner/receipt.json'));N=lambda z:np.linalg.norm(z,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
src=Path('work0330/repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
target=[(row['pair'],w)for row in j['rows']for w in row['childIncreasedWitnesses']];assert len(target)==1;keys,w=target[0];groups=[];data={}
for k,i in zip(keys,w[:2]):
 p=D/f'{k}-{tag}';X=np.fromfile(str(p)+'-rest.f64','<f8').reshape(-1,3);Y=np.fromfile(str(p)+'-posed.f32','<f4').reshape(-1,3);F=np.fromfile(str(p)+'-faces.u32','<u4').reshape(-1,3);par=np.fromfile(str(p)+'-parents.u32','<u4');oc=np.fromfile(str(p)+'-oldchild.u32','<u4');side=json.loads(gzip.decompress(Path(str(p)+'-exact.json.gz').read_bytes()));n=side['originalConformVertices'];V=[tuple(Q.from_float(float(t))for t in q)for q in X[:n]]+[tuple(Q(t)for t in q['exactWorld'])for q in side['sourceExactNew']];g=int(oc[i]);ix=np.flatnonzero(oc==g);T=[tuple(map(int,F[a]))for a in ix];m=next(z for z in r['rows']if z['muscle']==k);hm={h['sourceChild']:h for h in m['affected']};req={tuple(q)for q in hm.get(g,{}).get('constraintEdges',[])};g0={'X':X,'Y':Y,'F':F,'P':par,'OC':oc,'V':V,'ids':ix,'group':g,'T':T,'req':req,'sourcePath':p,'muscle':k};groups.append(g0);data[k]=g0;print(k,'oldChild',g,'triangles',len(T),'constraints',len(req),flush=True)
def states(g):
 T=g['T'];V=g['V'];X=g['X'];Y=g['Y'];n=cross(sub(V[T[0][1]],V[T[0][0]]),sub(V[T[0][2]],V[T[0][0]]));ax=max(range(3),key=lambda i:abs(n[i]));ab=[i for i in range(3)if i!=ax]
 def raw(a,b,c):
  a,b,c=[tuple(V[i][j]for j in ab)for i in (a,b,c)];return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
 sg=1 if raw(*T[0])>0 else -1;ori=lambda a,b,c:sg*raw(a,b,c)
 def canonical(t):
  a,b,c=t;assert ori(a,b,c);t=t if ori(a,b,c)>0 else(a,c,b);j=t.index(min(t));return t[j:]+t[:j]
 def state(T):return tuple(sorted(canonical(t)for t in T))
 def edges(T):
  d=defaultdict(list)
  for i,t in enumerate(T):
   for a,b in zip(t,t[1:]+t[:1]):d[tuple(sorted((a,b)))].append(i)
  return d
 @lru_cache(None)
 def valid(t):
  x=X[list(t)];y=Y[list(t)].astype(float);e=N(y-y[[1,2,0]])/N(x-x[[1,2,0]]);a=N(np.cross(y[1]-y[0],y[2]-y[0]))/N(np.cross(x[1]-x[0],x[2]-x[0]));return bool((e>=.5).all()and(e<=2).all()and .5<=a<=2)
 ini=state(T);ee=edges(ini);bd={e for e,v in ee.items()if len(v)==1};prot=bd|g['req'];seen={ini};queue=deque([ini]);validStates=[]
 while queue and len(seen)<500:
  z=queue.popleft()
  if all(valid(t)for t in z):validStates.append(z)
  es=edges(z)
  for (a,b),v in es.items():
   if len(v)!=2 or (a,b)in prot:continue
   i,j=v;c=next(q for q in z[i]if q not in(a,b));d=next(q for q in z[j]if q not in(a,b));ne=tuple(sorted((c,d)))
   if c==d or ne in es or ori(c,d,a)*ori(c,d,b)>=0:continue
   A=canonical((c,d,a));B=canonical((d,c,b));assert ori(*A)+ori(*B)==ori(*z[i])+ori(*z[j]);TT=state([q for l,q in enumerate(z)if l not in(i,j)]+[A,B])
   if TT not in seen:seen.add(TT);queue.append(TT)
 assert validStates
 return ini,validStates
a,aa=states(groups[0]);b,bb=states(groups[1]);print('valid states',len(aa),len(bb),flush=True)
@lru_cache(None)
def measure(f,g):
 p,q=groups;st,_=classifyQ([p['V'][i]for i in f],[q['V'][i]for i in g]);ty,_=classifyQ([exact([p['Y'][i]])[0]for i in f],[exact([q['Y'][i]])[0]for i in g])
 if ty in ('degenerate','separated'):return (int(ty=='degenerate'),0,0)
 return (int(st=='degenerate'),int(st!='separated'and st!='degenerate' and {'point':0,'segment':1,'area':2}[ty]>{'point':0,'segment':1,'area':2}[st]),int(st=='separated'))
def score(a,b):
 out=np.zeros(3,int)
 for f in a:
  for g in b:out+=measure(f,g)
 return tuple(map(int,out))
orig=score(a,b);best=(orig,a,b)
for A in aa:
 for B in bb:
  ss=score(A,B)
  if ss<best[0]:best=(ss,A,B)
print('target dimension/new before',orig,'after',best[0],flush=True)
rows=[];chosen=dict(zip(keys,best[1:]))
for row in r['rows']:
 k=row['muscle'];p=D/f'{k}-{tag}';z=D/f'{k}-{newtag}'
 for suff in ('-rest.f64','-posed.f32','-exact.json.gz'):shutil.copyfile(str(p)+suff,str(z)+suff)
 if k not in data:
  for suff in ('-faces.u32','-parents.u32','-oldchild.u32'):shutil.copyfile(str(p)+suff,str(z)+suff)
  rows.append(row);continue
 q=data[k];F=q['F'];P=q['P'];OC=q['OC'];ix=q['ids'];assert len(ix)==len(chosen[k])and(P[ix]==P[ix[0]]).all();F1=F.copy();F1[ix]=np.array(chosen[k],'<u4');F1.tofile(str(z)+'-faces.u32');P.tofile(str(z)+'-parents.u32');OC.tofile(str(z)+'-oldchild.u32')
 rows.append({**row,'facesSHA':H(F1.tobytes())})
(D/f'{newtag}-geometry0430.json').write_text(json.dumps({**r,'scope':__doc__,'rows':rows,'target':target,'before':orig,'after':best[0],'validStates':[len(aa),len(bb)],'releaseReady':False},indent=2))
