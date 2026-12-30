"""Same-time motion of linearly interpolated native decoded surface vertices.
Nonshared pairs only. Complete swept AABB and conservative SAT projections;
source-separated children get exact rational source labels and recursive
same-time separation. Existing source contacts/shared topology and actual
nonlinear rig require separate gates. No new numerical claim from caches."""
from pathlib import Path
import numpy as np,json,gzip,sys,hashlib,subprocess,time
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
D=Path('work2330self');P=Path('/tmp/native-lat-field0200');B=Path('work1730adaptexact/expanded-source');m=sys.argv[1];H=lambda x:hashlib.sha256(x).hexdigest();S=Q(111,20000);rec=json.load(open(B/'common-source-partition1200.json'));p=np.load(B/'compact-common-partition1200.npz');F=p['faces'];parent=p['parent'];used=p['used'];m0=json.load(open(P/'manifest.json'));n0=rec['sourceVertices'];new=json.load(gzip.open(B/'common-source-partition1200-exact.json.gz'))
def rd(k):
 q=m0['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
X=rd('sourceFloat32');F0=rd('faces');assert H(X.tobytes())==rec['sourceSHA']and H(F0.tobytes())==rec['sourceFacesSHA']
s=Path('work0700/repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
@lru_cache(None)
def original(j):return tuple(Q.from_float(float(v))for v in X[j])
@lru_cache(None)
def source(i):
 j=int(used[i]);return original(j)if j<n0 else tuple(Q(v)*S for v in new[j-n0])
@lru_cache(None)
def origpair(i,j):return classifyQ([original(int(k))for k in F0[i]],[original(int(k))for k in F0[j]])[0]
cache=Path('work2300/source-label-union-high2300.npz');r=json.load(open(cache.with_suffix('.json')));assert H(cache.read_bytes())==r['cacheSHA'];z=np.load(cache);identity={'facesSHA':H(F.astype('<u4').tobytes()),'parentSHA':H(parent.tobytes()),'usedSHA':H(used.tobytes()),'sourceSHA':rec['sourceSHA'],'sourceFacesSHA':rec['sourceFacesSHA'],'sourceExactSHA':rec['exactCoordinatesDecodedSHA'],'predicateSHA':H(s.encode())};assert json.loads(str(z['meta']))==r['identity']==identity
kind=['separated','point','segment','area','degenerate'];labels={tuple(map(int,x)):tuple(kind[y]for y in v)for x,v in zip(z['pairs'],z['labels'])};hits=0;fresh=0;sep=[];pairdata={};counts=Counter();t=time.time()
for ii,jj in np.fromfile(D/f'{m}-swept.u32','<u4').reshape(-1,2):
 i,j=int(ii),int(jj);assert i<j and not set(F[i])&set(F[j]);k=(i,j);v=labels.get(k)
 if v is None:
  v=classifyQ([source(int(x))for x in F[i]],[source(int(x))for x in F[j]])[0],origpair(*sorted((int(parent[i]),int(parent[j]))));fresh+=1
 else:hits+=1
 if (hits+fresh)%137==0:assert v==(classifyQ([source(int(x))for x in F[i]],[source(int(x))for x in F[j]])[0],origpair(*sorted((int(parent[i]),int(parent[j])))))
 counts[v]+=1
 if v[0]=='separated' or v[1]=='separated':sep.append(k);pairdata[k]=v
scan=json.load(open(D/f'{m}-sweep.json'));assert hits+fresh==scan['unresolved'];assert scan['sweptAabbPairs']==scan['fixedAxisCertified']+scan['sharedExcluded']+scan['unresolved'];print('source labels',m,hits,fresh,len(sep),counts,flush=True)
f=D/f'{m}-source-separated.u32';np.asarray(sep,'<u4').reshape(-1,2).tofile(f);out=D/f'{m}-unresolved.u32';A=Path('work2230render/recovered-pose-1.21875')/f'{m}-decoded.bin';C=Path('work2300renderhigh/recovered-pose-1.234375')/f'{m}-decoded.bin';fp=Path('work2230render/lat.u32');assert H(fp.read_bytes())==identity['facesSHA'];q0=json.load(open(A.with_name(f'{m}-split.json')));q1=json.load(open(C.with_name(f'{m}-split.json')));assert H(A.read_bytes())==q0['decodedSHA']and H(C.read_bytes())==q1['decodedSHA']
a=json.loads(subprocess.check_output([str(D/'linear-self2300'),str(A),str(C),str(fp),str(A),str(C),str(fp),str(f),str(out),'16'],text=True));assert len(sep)==a['subdivCertified']+a['unresolved'];rem=np.fromfile(out,'<u4').reshape(-1,2);assert len(rem)==a['unresolved'];bad=[];cnt=Counter();V0=np.fromfile(A,'<f8').reshape(-1,3);V1=np.fromfile(C,'<f8').reshape(-1,3)
for ii,jj in rem:
 i,j=int(ii),int(jj);v=pairdata[(i,j)];cnt[v]+=1
 if len(rem)>2000:continue
 z=[]
 for h in range(1,16):
  u=Q(h,16)
  def T(f):return [tuple((1-u)*Q.from_float(float(V0[k,d]))+u*Q.from_float(float(V1[k,d]))for d in range(3))for k in F[f]]
  ty,_=classifyQ(T(i),T(j))
  if ty!='separated':z.append([h,ty])
 if z:bad.append({'child':[i,j],'sourceChild':v[0],'sourceParent':v[1],'dyadicHits':z})
o={'scope':__doc__,'mode':m,'interval':[1.21875,1.234375],'positionSHA':[q0['decodedSHA'],q1['decodedSHA']],'broad':scan,'sourceLabelCacheHits':hits,'sourceLabelsFresh':fresh,'sourceClassifications':[{'child':v[0],'parent':v[1],'pairs':n}for v,n in counts.items()],'separatedPairsSubdivision':a,'unresolvedClassifications':[{'child':v[0],'parent':v[1],'pairs':n}for v,n in cnt.items()],'exactDyadicNewWitnesses':bad,'dyadicSamplingPerformed':len(rem)<=2000,'sharedAndExistingSourceContactNotCertifiedByThisAudit':True,'releaseReady':False,'seconds':time.time()-t};(D/f'{m}-receipt.json').write_text(json.dumps(o,indent=2));print('COMPLETE',m,a,len(bad),flush=True)
