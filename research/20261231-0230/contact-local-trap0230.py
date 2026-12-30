"""Exact source-separated contact audit at actual sampled p90 30/60.
Refined historical chart and ordinary stock meshes have different triangle
identities. Compare each to its own immutable rest surface; no direct
pair-identity equality, continuum/device or anatomical acceptance claim."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,subprocess,sys,time
from functools import lru_cache
from collections import Counter
D=Path('work0230trap');A=D/'payload';R=Path('/tmp/stock-trap0230');a=float(sys.argv[1]);mode=sys.argv[2];O=D/f'contacts-{mode}-{a:g}';O.mkdir(exist_ok=True);S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(R/'receipt.json'));assert r['allPassed']and len(r['source'])==17;pose=next(x for x in r['poses']if x['angle']==a);src=next(x for x in r['source']if x['id']=='v59TrapUpper')
def rd(d,q,dt):
 b=(d/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,dt).reshape(-1,3)
if mode=='candidate':
 m=json.load(open(A/'trap-compare-manifest.json'));p=A/f'trap-{a:g}.f32';assert H(p.read_bytes())==next(x['positionSHA']for x in m['rows']if x['angle']==a)
 V=np.fromfile(p,'<f4').astype('<f8').reshape(-1,3);F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);assert H(F.tobytes())==m['facesSHA']and H(X.tobytes())==m['sourceRestSHA']
else:
 V=rd(R,pose['files']['v59TrapUpper'],'<f4').astype('<f8');F=rd(R/'reference',src['files']['faces'],'<u4');X=rd(R/'reference',src['files']['rest'],'<f4')
if mode.startswith('local-'):
 radius=int(mode.split('-')[1]);P=D/f'local-{radius}-{a:g}.f32'
 man=json.load(open(D/('local-trap-mask-strength0230.json' if radius>100 else 'local-trap-mask0230.json')));expected=next(y['sha']for x in man['candidates']if x['radiusMm']==radius for y in x['rows']if y['angle']==a)
 assert H(P.read_bytes())==expected
 V=np.fromfile(P,'<f4').astype('<f8').reshape(-1,3)
if mode=='regularize-guard':
 P=D/f'regularize-guard-{a:g}.f32';man=json.load(open(D/'regularize-guard0230.json'));assert H(P.read_bytes())==next(x['sha']for x in man['rows']if x['angle']==a);V=np.fromfile(P,'<f4').astype('<f8').reshape(-1,3)
elif mode.startswith('regularize-'):
 radius=int(mode.split('-')[1]);P=D/f'regularize-{radius}-{a:g}.f32'
 man=json.load(open(D/'regularize-fan0230.json'));expected=next(y['sha']for x in man['candidates']if x['thresholdMm']==radius for y in x['rows']if y['angle']==a)
 assert H(P.read_bytes())==expected
 V=np.fromfile(P,'<f4').astype('<f8').reshape(-1,3)
vf=O/'trap-f64.bin';ff=O/'faces.u32';V.tofile(vf);F.tofile(ff)
s=Path('work0700/repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
@lru_cache(None)
def orig(i):
 q=tuple(Q.from_float(float(v))for v in X[i]);return tuple(x*S for x in q)if mode=='candidate'else q
@lru_cache(None)
def act(i):return tuple(Q.from_float(float(v))for v in V[i])
rows=[];t0=time.time()
for p in r['source']:
 k=p['id']
 if k=='v59TrapUpper':continue
 W=rd(R,pose['files'][k],'<f4');G=rd(R/'reference',p['files']['faces'],'<u4');Y=rd(R/'reference',p['files']['rest'],'<f4')
 @lru_cache(None)
 def y0(i):return tuple(Q.from_float(float(v))for v in Y[i])
 @lru_cache(None)
 def y1(i):return tuple(Q.from_float(float(v))for v in W[i])
 out=O/(k+'-pairs.u32');broad=json.loads(subprocess.check_output([str(D/'strict-triangle-mixed1600'),str(vf),str(ff),str(R/pose['files'][k]['name']),str(R/'reference'/p['files']['faces']['name']),str(out)],text=True))
 pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==broad['exactCandidates'];counts=Counter();new=[];unc=[];inc=[]
 for ii,jj in pairs:
  i,j=int(ii),int(jj);ty,val=classifyQ([act(int(v))for v in F[i]],[y1(int(v))for v in G[j]])
  counts['actual-'+ty]+=1
  if ty=='separated':continue
  if ty=='degenerate':unc.append([i,j]);continue
  st,sv=classifyQ([orig(int(v))for v in F[i]],[y0(int(v))for v in G[j]])
  counts['source-'+st]+=1
  if st=='degenerate':unc.append([i,j]);continue
  if st=='separated':new.append([i,j,ty])
  elif {'point':0,'segment':1,'area':2}[ty]>{'point':0,'segment':1,'area':2}[st]:inc.append([i,j,st,ty])
 row={'muscle':k,'broad':broad,'counts':dict(counts),'newSourceSeparated':len(new),'dimensionIncreased':len(inc),'unresolved':len(unc),'newWitnesses':new,'increasedWitnesses':inc,'unresolvedWitnesses':unc};rows.append(row);print(k,len(new),len(inc),len(unc),flush=True)
 y0.cache_clear();y1.cache_clear()
 (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'mode':mode,'angle':a,'geometrySHA':H(V.tobytes()),'rows':rows,'releaseReady':False},indent=2))
q={'scope':__doc__,'mode':mode,'angle':a,'geometrySHA':H(V.tobytes()),'sourceRestSHA':H(X.tobytes()),'sourceFacesSHA':H(F.tobytes()),'rows':rows,'summary':{k:sum(x[k]for x in rows)for k in ['newSourceSeparated','dimensionIncreased','unresolved']},'all16':len(rows)==16,'seconds':time.time()-t0,'releaseReady':False};(O/'receipt.json').write_text(json.dumps(q,indent=2));print('COMPLETE',q['summary'],q['seconds'],flush=True)
