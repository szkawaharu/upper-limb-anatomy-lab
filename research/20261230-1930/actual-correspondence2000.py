"""Exact intersection endpoints of the accepted ACTUAL .9375 geometry
and stock triangles. Barycentric correspondences are numerical transport
witnesses, not new anatomical attachment points. Preserve original owners."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np,json,gzip,hashlib,sys,collections
D=Path('work2000advance');A=Path('work1930bonefix9375') if sys.argv[1]=='slide' else Path('work1930hi9375');R=Path('/tmp/stock-native1830-refine');B=Path('work1800/expanded-source');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);p=np.load(B/'compact-common-partition1200.npz');F=p['faces'];m=sys.argv[1];tag='prism';P=A/'prism-pose-0.9375';V=np.fromfile(P/f'{m}-decoded.bin','<f8').reshape(-1,3);q=json.load(open(P/f'{m}-split.json'));assert H(V.tobytes())==q['decodedSHA'] and H(F.tobytes())==q['facesSHA'];sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==.9375)
s=Path('work0700/repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
x=Path('work1730attach/source-contact-correspondence1730.py').read_text();exec(compile(x[x.index('def bary('):x.index('rows=[];seen=set()')],'endpoint/bary','exec'))
@lru_cache(None)
def pt(i):return tuple(Q.from_float(float(v))for v in V[i])
rows=[];counts={};seen=set();verified=0
for k in ['v58Serratus','v59TrapLower']:
 q0=next(x for x in sr['source']if x['id']==k);f=R/pose['files'][k]['name'];g=R/'reference'/q0['files']['faces']['name'];assert H(f.read_bytes())==pose['files'][k]['sha'] and H(g.read_bytes())==q0['files']['faces']['sha'];Y=np.fromfile(f,'<f4').reshape(-1,3);G=np.fromfile(g,'<u4').reshape(-1,3)
 @lru_cache(None)
 def stock(i):return tuple(Q.from_float(float(v))for v in Y[i])
 pairs=np.fromfile(A/f'{tag}-{m}-{k}-possible.u32','<u4').reshape(-1,2);cnt=collections.Counter()
 for ix,jx in pairs:
  i,j=int(ix),int(jx);U=[pt(int(v))for v in F[i]];T=[stock(int(v))for v in G[j]];ps,t=endpoints(U,T);cnt[t]+=1
  if (i+j)%17==0:assert classifyQ(U,T)[0]==t;verified+=1
  for p0 in ps:
   u=bary(p0,U);v=bary(p0,T)
   # Keep all distinct triangle/point combinations, since face indices
   # matter even at the same geometric contact along a shared edge.
   key=(k,i,j,p0)
   if key in seen:continue
   seen.add(key);rows.append({'muscle':k,'child':i,'neighbor':j,'nativeWeights':[float(z)for z in u],'stockWeights':[float(z)for z in v],'actualPointMm':[float(z/S)for z in p0],'kind':t})
 counts[k]=dict(cnt);print(m,k,dict(cnt),len(rows),flush=True)
 stock.cache_clear()
o={'scope':__doc__,'mode':m,'angle':.9375,'facesSHA':H(F.tobytes()),'decodedSHA':H(V.tobytes()),'sourceClassifications':counts,'independentPredicateChecks':verified,'correspondences':rows,'releaseReady':False};(D/f'actual-correspondence-{m}.json.gz').write_bytes(gzip.compress(json.dumps(o,separators=(',',':')).encode(),mtime=0));print('COMPLETE',m,len(rows),verified,flush=True)
