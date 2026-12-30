"""Contact of source-conforming native lat with all 16 other exact stock
muscles at original neutral model control. Robust actual F32 AABB and
projection separation, then exact rational classification. Child contact
and newly intersecting original parent/stock-face identities separated.
No whole-body continuous or medical acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys,subprocess,gzip,time
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
D=Path('../../work1300/results');R=Path('research');P=Path('/tmp/native-lat-field0200');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];base=Path(sys.argv[2]);variant=sys.argv[3];tag=sys.argv[4]
part=np.load(base/('compact-common-partition1200.npz'if variant=='compact'else'common-source-partition1200.npz'));rec=json.load(open(base/'common-source-partition1200.json'));F=part['faces'].astype('<u4');parent=part['parent'];n=rec['sourceVertices'];used=part['used']if variant=='compact'else np.arange(len(part['source']))
vpath=base/f'{variant}-common-{mode}1200.f32';V=np.fromfile(vpath,'<f4').reshape(-1,3);assert len(V)==len(used)
if variant=='compact':
 q=json.load(open(base/'compact-common-partition1200.json'));assert H(F.tobytes())==q['facesSHA']and H(parent.tobytes())==q['parentSHA']and H(used.tobytes())==q['usedSHA'];q=next(x for x in json.load(open(base/'compact-common-metrics1200.json'))['rows']if x['mode']==mode)
else:
 assert H(F.tobytes())==rec['facesSHA']and H(parent.tobytes())==rec['parentsSHA'];q=json.load(open(base/f'conforming-common-{mode}1200.json'))
assert H(V.tobytes())==q['positionSHA']
M=json.load(open(P/'manifest.json'))
def rd(k):
 a=M['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X0=rd('sourceFloat32');F0=rd('faces').astype(int);assert H(X0.tobytes())==rec['sourceSHA']and H(rd('faces').tobytes())==rec['sourceFacesSHA'];raw=(base/'common-source-partition1200-exact.json.gz').read_bytes();assert H(raw)==rec['exactCoordinatesGzipSHA'];new=json.loads(gzip.decompress(raw));assert len(new)==rec['newVertices']
s=(R/'pec_three_exact_contact1230.py').read_text();a=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U');exec(compile(a,'exact pair helper','exec'))
@lru_cache(None)
def original(i):return tuple(Q.from_float(float(c))for c in X0[i])
@lru_cache(None)
def source(i):
 j=int(used[i]);return original(j)if j<n else tuple(Q(x)*S for x in new[j-n])
@lru_cache(None)
def actual(i):return tuple(Q.from_float(float(c))for c in V[i])
root=Path('/tmp/stock-native1100');sr=json.load(open(root/'receipt.json'));old=json.load(open('../../work1100/results/stock-low-receipt1100.json'));assert sr['allPassed']and len(sr['source'])==17 and sr==old
pose=next(p for p in sr['poses']if p['angle']==.25)
def loadf(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
fp=D/(tag+'-faces.u32');F.tofile(fp);result={'scope':__doc__,'mode':mode,'variant':variant,'positionSHA':H(V.tobytes()),'sourceSHA':H(X0.tobytes()),'sourceFacesSHA':H(rd('faces').tobytes()),'stockReceiptSHA':H((root/'receipt.json').read_bytes()),'rows':[],'releaseReady':False}
dim={'separated':-1,'point':0,'segment':1,'area':2}
for r in sr['source']:
 k=r['id']
 if k=='v59Lat' or (len(sys.argv)>5 and k not in sys.argv[5:]):continue
 t=loadf(root/'reference',r['files']['rest'],'<f4');w=loadf(root,pose['files'][k],'<f4');g=loadf(root/'reference',r['files']['faces'],'<u4')
 @lru_cache(None)
 def st(i):return tuple(Q.from_float(float(x))for x in t[i])
 @lru_cache(None)
 def sw(i):return tuple(Q.from_float(float(x))for x in w[i])
 @lru_cache(None)
 def origpair(i,j):return classifyQ([original(int(x))for x in F0[i]],[st(int(x))for x in g[j]])[0]
 # Previous source-pair receipt is retained to compare identities; for
 # new exact parent claims, recompute source triangle predicate directly.
 cache=Path('../../work1100/results')/('low-rest-pairs-'+k+'1100.npz');oldpairs=None
 if cache.exists():
  q=np.load(cache);assert str(q['latSHA'])==H(X0.tobytes())and str(q['stockSHA'])==H(t.tobytes());oldpairs=set(map(tuple,q['pairs'].tolist()));oldunc=set(map(tuple,q['uncertain'].tolist()))
 bp=D/(tag+'-'+k+'-possible.u32');r0=json.loads(subprocess.check_output([str(D/'strict-triangle-broad1230'),str(vpath),str(fp),str(root/pose['files'][k]['name']),str(root/'reference'/r['files']['faces']['name']),str(bp)],text=True));pairs=np.fromfile(bp,'<u4').reshape(-1,2);assert len(pairs)==r0['exactCandidates']
 cnt=Counter();newchild=[];newparent=set();hitparent=set();unc=[];maxlen=maxarea=0.
 for ii,jj in pairs:
  i,j=map(int,(ii,jj));p=int(parent[i]);ty,m=classifyQ([actual(int(x))for x in F[i]],[sw(int(x))for x in g[j]]);cnt[ty]+=1
  if ty=='separated':continue
  if ty=='degenerate':unc.append([i,j,p]);continue
  hitparent.add((p,j));pt=origpair(p,j);st0,_=classifyQ([source(int(x))for x in F[i]],[st(int(x))for x in g[j]])
  if pt=='separated':
   newparent.add((p,j));cnt['newSeparatedParentChildHits']+=1
   if ty=='segment':maxlen=max(maxlen,float(m)**.5/float(S))
   if ty=='area':maxarea=max(maxarea,float(m)**.5/float(S)**2)
  if st0=='degenerate':unc.append([i,j,p]);continue
  if st0=='separated' or dim[ty]>dim[st0]:
   cnt['sourceChildSeparated' if st0=='separated'else 'increasedDimension']+=1;newchild.append({'child':i,'originalParent':p,'neighborFace':j,'sourceChild':st0,'sourceParent':pt,'actual':ty})
 row={'muscle':k,'poseSHA':pose['files'][k]['sha'],'broad':r0,'classifications':dict(cnt),'actualIntersectingOriginalParentPairs':len(hitparent),'newSourceSeparatedParentPairs':len(newparent),'preexistingSourceParentPairs':len(hitparent-newparent),'maxNewSegmentMm':maxlen,'maxNewAreaMm2':maxarea,'newOrIncreasedChildWitnesses':len(newchild),'unresolved':len(unc),'previousSourceParentPairs':len(oldpairs)if oldpairs is not None else None,'previousSourceUncertain':len(oldunc)if oldpairs is not None else None}
 if oldpairs is not None:
  row['newParentVsOldCached']=len(hitparent-oldpairs);row['missingInOldCacheButExactSourceHit']=len((hitparent-newparent)-oldpairs)
 result['rows'].append(row);(D/(tag+'-'+k+'-witness.json.gz')).write_bytes(gzip.compress(json.dumps({'newSeparatedParents':sorted(newparent),'newOrIncreasedChildren':newchild,'unresolved':unc},separators=(',',':')).encode(),mtime=0));(D/(tag+'-neighbors.json')).write_text(json.dumps(result,indent=2));print(row,flush=True)
 # Release cached rational neighbor data and optional large pair file.
 st.cache_clear();sw.cache_clear();origpair.cache_clear()
result['summary']={'muscles':len(result['rows']),'newSourceSeparatedParentPairs':sum(r['newSourceSeparatedParentPairs']for r in result['rows']),'unresolved':sum(r['unresolved']for r in result['rows']),'newOrIncreasedChildWitnesses':sum(r['newOrIncreasedChildWitnesses']for r in result['rows'])};(D/(tag+'-neighbors.json')).write_text(json.dumps(result,indent=2));print('COMPLETE',result['summary'],flush=True)
