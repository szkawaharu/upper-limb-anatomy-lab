"""Distinguish new Float32 contacts from exact common-map contacts on
the compact shifted source partition; exact separating axes and
source-relative witness identities. No coordinate edits."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys
from fractions import Fraction as Q
from functools import lru_cache
D=Path('../../work1230/results');B=Path('../../work1230/phase');P=Path('/tmp/native-lat-field0200');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];tag='phase-compact-'+mode
r=json.load(open(B/'common-source-partition1200.json'));c=np.load(B/'compact-common-partition1200.npz');F=c['faces'];parent=c['parent'];used=c['used'];n=r['sourceVertices'];V=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3)
m=json.load(open(P/'manifest.json'));a=m['files']['sourceFloat32'];X0=np.fromfile(P/a['file'],a['dtype']).reshape(a['shape']);f=m['files']['faces'];F0=np.fromfile(P/f['file'],f['dtype']).reshape(f['shape']);assert H(X0.tobytes())==r['sourceSHA']
new=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()))
g=np.load(Path('../../work1200/results')/f'constrained-phase-{mode}-8-0.2-300-0.49-0.171200.npz');W=g['mapped'];lo=tuple(Q.from_float(float(x))for x in g['origin']);h=Q.from_float(float(g['step']));nn=tuple(g['sourceShape']);hi=tuple(lo[k]+h*(nn[k]-1)for k in range(3))
s=(Path('research')/'pec_three_exact_contact1230.py').read_text();s=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U');exec(compile(s,'exact rational helper','exec'))
@lru_cache(None)
def src(i):
 j=int(used[i]);return tuple(Q.from_float(float(x))for x in X0[j])if j<n else tuple(Q(x)*S for x in new[j-n])
@lru_cache(None)
def node(k):return tuple(Q.from_float(float(x))for x in W[k])
@lru_cache(None)
def mapped(i):
 x=tuple(v/S for v in src(i))
 if any(x[j]<lo[j]or x[j]>hi[j]for j in range(3)):return src(i)
 k=tuple(min(int(nn[j])-2,int((x[j]-lo[j])//h))for j in range(3));u=[(x[j]-lo[j]-h*k[j])/h for j in range(3)];o=sorted(range(3),key=lambda j:-u[j]);v=[u[j]for j in o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert all(z>=0 for z in w)and sum(w)==1
 p0=list(k);p1=p0.copy();p1[o[0]]+=1;p2=p1.copy();p2[o[1]]+=1;p3=[k[j]+1 for j in range(3)];N=[node(tuple(p))for p in [p0,p1,p2,p3]]
 return tuple(sum(w[i]*N[i][j]for i in range(4))*S for j in range(3))
def sep(A,B):
 ea=[sub(A[(i+1)%3],A[i])for i in range(3)];eb=[sub(B[(i+1)%3],B[i])for i in range(3)];na=cross(ea[0],ea[1]);nb=cross(eb[0],eb[1]);axes=[na,nb]+[cross(a,b)for a in ea for b in eb]+[cross(na,a)for a in ea]+[cross(nb,b)for b in eb];out=[]
 for v in axes:
  if not any(v):continue
  aa=[dot(p,v)for p in A];bb=[dot(p,v)for p in B];gap=min(bb)-max(aa)
  if gap<=0:
   gap=min(aa)-max(bb);v=tuple(-x for x in v)
  if gap>0:
   z=float(gap)/(float(norm2(v))**.5);out.append((z,v,gap))
 if not out:return None
 return max(out,key=lambda a:a[0])
def actual(i):return tuple(Q.from_float(float(x))for x in V[i])
def row(a,b,i,j,kind):
 A=[mapped(int(x))for x in a];B0=[mapped(int(x))for x in b]if kind=='native'else[jj for jj in b];ty,y=classifyQ(A,B0);q=sep(A,B0)
 out={'kind':kind,'child':[int(i),int(j)],'exactMapType':ty,'exactMapMeasureMmOrMm2':float(y)**.5/float(S)**(2 if ty=='area'else 1)if ty in ('area','segment')else 0.,'mappedDisplacementMaxMm':max(float(norm2(sub(mapped(int(x)),src(int(x)))))**.5/float(S)for x in a)}
 if q:
  z,v,gap=q;norm=float(norm2(v))**.5;out['separatorAxis']=[float(x)/norm for x in v];out['exactMapGapMm']=z/float(S);out['separatorExactAxis']=[str(x)for x in v];out['separatorExactGap']=str(gap)
 return out
w=json.loads(gzip.decompress((D/(tag+'-nonshared-witness.json.gz')).read_bytes()))
rows=[]
for x in w['newOrIncreased']:
 if x['sourceParent']!='separated':continue
 i,j=x['child'];a,b=F[i],F[j];o=row(a,b,i,j,'native');o['parent']=x['parent'];o['actualMeasureMmOrMm2']=x['actualMeasureMmOrMm2'];o['verticesA']=a.tolist();o['verticesB']=b.tolist();rows.append(o)
# External stock neighbor exact pose.
root=Path('/tmp/stock-native1100');rr=json.load(open(root/'receipt.json'));pose=next(x for x in rr['poses']if x['angle']==0);rest=next(x for x in rr['source']if x['id']=='v58Serratus')
def loadf(root,r,dtype):b=(root/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
Y=loadf(root,pose['files']['v58Serratus'],'<f4');G=loadf(root/'reference',rest['files']['faces'],'<u4')
q=json.loads(gzip.decompress((D/(tag+'-v58Serratus-witness.json.gz')).read_bytes()))
for x in q['newOrIncreasedChildren']:
 if x['sourceParent']!='separated':continue
 i,j=x['child'],x['neighborFace'];a=F[i];b=[tuple(Q.from_float(float(v))for v in Y[k])for k in G[j]];o=row(a,b,i,j,'serratus');o['parent']=[x['originalParent'],j];o['verticesA']=a.tolist();o['neighborVertices']=G[j].tolist()
 orig=[tuple(Q.from_float(float(v))for v in X0[k])for k in F0[x['originalParent']]];o['originalLatVsPosedStockType']=classifyQ(orig,b)[0];rows.append(o)
(D/(tag+'-exact-residual1230.json')).write_text(json.dumps({'mode':mode,'rows':rows,'releaseReady':False},indent=2))
for kind in ['native','serratus']:
 a=[x for x in rows if x['kind']==kind];print(kind,len(a),'types',dict(__import__('collections').Counter(x['exactMapType']for x in a)),'gaps',[x.get('exactMapGapMm')for x in a],'maxDisplacement',[round(x['mappedDisplacementMaxMm'],6)for x in a],flush=True)
