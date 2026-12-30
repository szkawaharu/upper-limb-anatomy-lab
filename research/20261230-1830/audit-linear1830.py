"""Linear interpolation of stored decoded source samples and stock arrays: rigorous
conservative same-time separation certificate for source-separated child pairs.
Pre-existing contacts not certified for dimension; no nonlinear rig/device claim."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,sys,subprocess,time
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
D=Path('work1830');P=Path('/tmp/native-lat-field0200');R=Path('/tmp/stock-native1800-dense');B=Path('work1800/expanded-source');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
m=sys.argv[1];a=float(sys.argv[2]);b=float(sys.argv[3]);O=D/f'linear-{m}-{a:g}-{b:g}';O.mkdir(exist_ok=True);p=np.load(B/'compact-common-partition1200.npz');F=p['faces'];parent=p['parent'];used=p['used'];rec=json.load(open(B/'common-source-partition1200.json'));n0=rec['sourceVertices'];new=json.load(gzip.open(B/'common-source-partition1200-exact.json.gz'));manifest=json.load(open(P/'manifest.json'));sr=json.load(open(R/'receipt.json'));poses={q['angle']:q for q in sr['poses']}
def rd(k):
 q=manifest['files'][k];v=(P/q['file']).read_bytes();assert H(v)==q['sha256'];return np.frombuffer(v,q['dtype']).reshape(q['shape'])
X=rd('sourceFloat32');F0=rd('faces').astype(int);assert H(X.tobytes())==rec['sourceSHA'] and H(F0.astype('<u4').tobytes())==rec['sourceFacesSHA']
def pose(a):
 d={.5625:Path('work1800lower/disjunctive-pose-0.5625'),.625:Path('work1800bridge/disjunctive-pose-0.625'),.6875:Path('work1800mid/disjunctive-pose-0.6875'),.75:Path('work1730adaptexact')/('joint-pose-0.75'if m=='fixed' else'finalslide-pose-0.75')}[a];q=json.load(open(d/f'{m}-split.json'));v=d/f'{m}-decoded.bin';assert H(v.read_bytes())==q['decodedSHA'] and q['facesSHA']==H(F.tobytes());return v
A0=pose(a);A1=pose(b);fp=O/'faces.u32';F.astype('<u4').tofile(fp);V0=np.fromfile(A0,'<f8').reshape(-1,3);V1=np.fromfile(A1,'<f8').reshape(-1,3)
s=Path('work0700/repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
@lru_cache(None)
def orig(i):return tuple(Q.from_float(float(x))for x in X[i])
@lru_cache(None)
def source(i):
 j=int(used[i]);return orig(j)if j<n0 else tuple(Q(x)*S for x in new[j-n0])
def load(d,f,dt):
 v=(d/f['name']).read_bytes();assert H(v)==f['sha'];return np.frombuffer(v,dt).reshape(-1,3)
rows=[];t=time.time()
for q in sr['source']:
 k=q['id']
 if k=='v59Lat':continue
 b0=R/poses[a]['files'][k]['name'];b1=R/poses[b]['files'][k]['name'];g0=R/'reference'/q['files']['faces']['name'];G=load(R/'reference',q['files']['faces'],'<u4');Xb=load(R/'reference',q['files']['rest'],'<f4');U0=load(R,poses[a]['files'][k],'<f4');U1=load(R,poses[b]['files'][k],'<f4')
 args=['work1830/linear-sweep1830',str(A0),str(A1),str(fp),str(b0),str(b1),str(g0)];f=O/(k+'-swept.u32');scan=json.loads(subprocess.check_output(args+[str(f)],text=True));pairs=np.fromfile(f,'<u4').reshape(-1,2);assert len(pairs)==scan['unresolved']
 @lru_cache(None)
 def st(i):return tuple(Q.from_float(float(x))for x in Xb[i])
 physical=[];cnt=Counter()
 for ix,jx in pairs:
  i,j=int(ix),int(jx);ty,_=classifyQ([source(int(x))for x in F[i]],[st(int(x))for x in G[j]]);cnt[ty]+=1
  if ty=='separated':physical.append((i,j))
 inp=O/(k+'-source-separated.u32');np.asarray(physical,'<u4').reshape(-1,2).tofile(inp);out=O/(k+'-unresolved.u32');res=json.loads(subprocess.check_output(args+[str(inp),str(out),'14'],text=True));assert len(physical)==res['subdivCertified']+res['unresolved'];remaining=np.fromfile(out,'<u4').reshape(-1,2);w=[]
 # Exact dyadic midpoints on unresolved pairs: no claim that absence at
 # sampled midpoints proves separation.
 for ix,jx in remaining:
  i,j=int(ix),int(jx);hits=[]
  for h in range(1,16):
   u=Q(h,16)
   A=[tuple((1-u)*Q.from_float(float(V0[v,l]))+u*Q.from_float(float(V1[v,l]))for l in range(3))for v in F[i]]
   B1=[tuple((1-u)*Q.from_float(float(U0[v,l]))+u*Q.from_float(float(U1[v,l]))for l in range(3))for v in G[j]]
   ty,z=classifyQ(A,B1)
   if ty!='separated':hits.append({'t':str(u),'type':ty})
  origty=classifyQ([orig(int(v))for v in F0[parent[i]]],[st(int(v))for v in G[j]])[0];w.append({'child':i,'parent':int(parent[i]),'stockFace':j,'sourceParent':origty,'dyadicWitnesses':hits})
 row={'muscle':k,'swept':scan,'sourceAmbiguousClassifications':dict(cnt),'subdivision':res,'sourceSeparatedUnresolved':len(w),'exactNewDyadicWitnessPairs':sum(bool(x['dyadicWitnesses'])for x in w),'witnesses':w};rows.append(row);(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'mode':m,'interval':[a,b],'rows':rows,'releaseReady':False},indent=2));print(k,scan['sweptAabbPairs'],scan['unresolved'],len(physical),res['unresolved'],row['exactNewDyadicWitnessPairs'],flush=True)
 st.cache_clear()
q={'scope':__doc__,'mode':m,'interval':[a,b],'rows':rows,'sourceSeparatedUnresolved':sum(z['sourceSeparatedUnresolved']for z in rows),'exactNewDyadicWitnessPairs':sum(z['exactNewDyadicWitnessPairs']for z in rows),'all16':len(rows)==16,'seconds':time.time()-t,'releaseReady':False};(O/'receipt.json').write_text(json.dumps(q,indent=2));print('COMPLETE',q['sourceSeparatedUnresolved'],q['exactNewDyadicWitnessPairs'],flush=True)
