"""Exact actual-Float32 native surface contact audit of a source-conforming
partition. Complete exact binary32 AABB BVH and conservative separation
projection, then exact rational candidate/source child classification.
Shared topological features independently checked in integer arithmetic.
Original separated parent pairs, new child contact, increased dimension
and degenerate uncertainty are separately retained. No clinical/release claim."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,sys,subprocess,importlib.util,time
from fractions import Fraction as Q
from collections import Counter,defaultdict
from functools import lru_cache
D=Path('../../work1230/results');R=Path('research');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
mode=sys.argv[1];base=Path(sys.argv[2]);variant=sys.argv[3];tag=sys.argv[4]
# base is an artifact-specific directory. A zero-phase file cannot be
# silently compared to a shifted certificate.
rec=json.load(open(base/'common-source-partition1200.json'));part=np.load(base/('compact-common-partition1200.npz'if variant=='compact'else'common-source-partition1200.npz'))
F=part['faces'].astype('<u4');parent=part['parent'].astype(int);n=rec['sourceVertices'];used=part['used']if variant=='compact'else np.arange(len(part['source']))
vpath=base/f'{variant}-common-{mode}1200.f32';V=np.fromfile(vpath,'<f4').reshape(-1,3);assert len(V)==len(used)==len(part['source'])
if variant=='compact':
 cr=json.load(open(base/'compact-common-partition1200.json'));assert H(F.tobytes())==cr['facesSHA']and H(part['parent'].tobytes())==cr['parentSHA']and H(used.tobytes())==cr['usedSHA']
 vr=next(x for x in json.load(open(base/'compact-common-metrics1200.json'))['rows']if x['mode']==mode);assert H(V.tobytes())==vr['positionSHA']
else:
 vr=json.load(open(base/f'conforming-common-{mode}1200.json'));assert H(V.tobytes())==vr['positionSHA']and H(F.tobytes())==rec['facesSHA']and H(part['parent'].tobytes())==rec['parentsSHA']
M=json.load(open(P/'manifest.json'))
def rd(k):
 a=M['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X0=rd('sourceFloat32');F0=rd('faces').astype(int);assert H(X0.tobytes())==rec['sourceSHA'] and H(rd('faces').tobytes())==rec['sourceFacesSHA']and np.array_equal(used[:n],np.arange(n))
labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];pl=labels[F0[:,0]];assert (labels[F0]==pl[:,None]).all();fl=pl[parent]
raw=(base/'common-source-partition1200-exact.json.gz').read_bytes();assert H(raw)==rec['exactCoordinatesGzipSHA'];srcnew=json.loads(gzip.decompress(raw));assert len(srcnew)==rec['newVertices']
s=(R/'pec_three_exact_contact1230.py').read_text()
a=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U')
exec(compile(a,'exact rational pair helper','exec'))
# Independent known stored-float contact fixtures and exact parent comparison.
T=[(Q(0),Q(0),Q(0)),(Q(2),Q(0),Q(0)),(Q(0),Q(2),Q(0))]
assert classifyQ(T,T)==('area',Q(4));assert classifyQ(T,[tuple(x+Q(1)if i==2 else x for i,x in enumerate(t))for t in T])[0]=='separated'
@lru_cache(None)
def original(i):return tuple(Q.from_float(float(c))for c in X0[i])
@lru_cache(None)
def source(i):
 j=int(used[i]);return original(j)if j<n else tuple(Q(x)*S for x in srcnew[j-n])
@lru_cache(None)
def actual(i):return tuple(Q.from_float(float(c))for c in V[i])
@lru_cache(None)
def origpair(i,j):return classifyQ([original(int(k))for k in F0[i]],[original(int(k))for k in F0[j]])[0]
dim={'separated':-1,'point':0,'segment':1,'area':2}
def measure(ty,q):return (float(q)**.5/(float(S)**(2 if ty=='area'else 1)))if ty in ('segment','area')else 0.
out={'scope':__doc__,'tag':tag,'mode':mode,'variant':variant,'positionSHA':H(V.tobytes()),'facesSHA':H(F.tobytes()),'gridSHA':vr.get('gridSHA'),'sourceSHA':rec['sourceSHA'],'childFaces':len(F),'sourceParentCoverage':int(np.unique(parent).size),'rows':{},'releaseReady':False}
fp=D/(tag+'-faces.u32');F.tofile(fp);bp=D/(tag+'-exactpairs.u32');broad=json.loads(subprocess.check_output([str(D/'strict-triangle-broad1230'),str(vpath),str(fp),'self',str(bp)],text=True));pairs=np.fromfile(bp,'<u4').reshape(-1,2);assert len(pairs)==broad['exactCandidates']
out['broad']=broad;print('complete broad',broad,flush=True)
new=[];unresolved=[];overall=Counter();group=defaultdict(Counter);parents=defaultdict(set);start=time.time()
for ii,jj in pairs:
 i,j=map(int,(ii,jj));a,b=map(int,(parent[i],parent[j]));partkey=tuple(sorted([int(fl[i]),int(fl[j])]))
 u=[actual(int(k))for k in F[i]];v=[actual(int(k))for k in F[j]];ty,y=classifyQ(u,v);overall[ty]+=1
 if ty=='separated':continue
 if ty=='degenerate':
  group[partkey]['unresolvedActualDegenerate']+=1;unresolved.append([i,j,a,b]);continue
 st,x=classifyQ([source(int(k))for k in F[i]],[source(int(k))for k in F[j]])
 if st=='degenerate':
  group[partkey]['unresolvedSourceDegenerate']+=1;unresolved.append([i,j,a,b]);continue
 pt=origpair(*sorted((a,b)))
 group[partkey]['actualHits']+=1;group[partkey]['sourceChild'+st]+=1
 # Old parent separation is a strict additional-contact failure. Also
 # separately retain newly intersecting source-separated child pairs,
 # including children of the same or already intersecting original face.
 if pt=='separated':
  group[partkey]['newSeparatedParentChildHits']+=1;parents[partkey].add(tuple(sorted((a,b))))
 if st=='separated' or dim[ty]>dim[st]:
  key='newChild' if st=='separated'else'increasedDimension'
  group[partkey][key]+=1;new.append({'child':[i,j],'parent':[a,b],'sourceChild':st,'sourceParent':pt,'actual':ty,'actualMeasureMmOrMm2':measure(ty,y)})
 if len(new)%10000==0 and len(new)>0:pass
out['nonshared']={'classifications':dict(overall),'rows':[{'parts':list(k),**dict(v),'newSeparatedParentPairs':len(parents[k])}for k,v in sorted(group.items())],'newOrIncreasedChildWitnesses':len(new),'newSeparatedParentPairs':sum(map(len,parents.values())),'unresolved':len(unresolved)}
print('nonshared complete',out['nonshared'],'elapsed',round(time.time()-start,1),flush=True)
w={'newOrIncreased':new,'unresolved':unresolved,'newSeparatedParentPairs':[{'parts':k,'pairs':sorted(v)}for k,v in parents.items()]}
(D/(tag+'-nonshared-witness.json.gz')).write_bytes(gzip.compress(json.dumps(w,separators=(',',':')).encode(),mtime=0))
(D/(tag+'-contact.json')).write_text(json.dumps(out,indent=2))
# Shared vertices/edges: skip only pairs both absolutely unchanged
# original source triangles (no generated points, no changed coordinate).
sp=importlib.util.spec_from_file_location('shared',Path('../../work1100/results/exact-shared-feature1100.py'));sh=importlib.util.module_from_spec(sp);sp.loader.exec_module(sh)
changed=np.ones(len(V),bool);changed[:n]=np.any(V[:n]!=X0,axis=1);active=changed[F].any(1)
ps=sh.pair_list(F,active);print('shared pairs',len(ps),flush=True)
z=sh.audit(V,F,ps);added=[];pre=[];unc=[];counts=Counter()
class Src:
 def __getitem__(self,i):return source(int(i))
src=Src()
for w in z['witnesses']:
 i,j=w['pair'];f,g=tuple(map(int,F[i])),tuple(map(int,F[j]));a,b=map(int,(parent[i],parent[j]));aa=[source(k)for k in f];bb=[source(k)for k in g];nn=sh.cross(sh.sub(aa[1],aa[0]),sh.sub(aa[2],aa[0]));mm=sh.cross(sh.sub(bb[1],bb[0]),sh.sub(bb[2],bb[0]))
 st=sh.relation(src,f,g,nn,mm);row={'child':[i,j],'parent':[a,b],'source':st,'actual':w['kind']}
 if w['kind']in ('degenerate','invalid-cut')or st in ('degenerate','invalid-cut'):unc.append(row)
 elif st.startswith('ok'):added.append(row)
 else:pre.append(row)
 counts[st+'->'+w['kind']]+=1
out['shared']={'totalPairs':z['totalPairs'],'integerScale':z['integerScale'],'actualClassifications':z['counts'],'newExtra':len(added),'preexistingExtra':len(pre),'unresolved':len(unc),'transitions':dict(counts)}
(D/(tag+'-shared-witness.json.gz')).write_bytes(gzip.compress(json.dumps({'added':added,'preexisting':pre,'unresolved':unc},separators=(',',':')).encode(),mtime=0))
(D/(tag+'-contact.json')).write_text(json.dumps(out,indent=2))
print('shared complete',out['shared'],flush=True)
