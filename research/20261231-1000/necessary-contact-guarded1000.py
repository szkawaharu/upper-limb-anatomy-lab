"""Exact necessary-rejection witnesses on actual split-decoded conforming
component chart at 90 degrees. Stops at a small number of proven new
source-parent contacts because point bone contact already rejects this
candidate. Not a complete pair-count, neighbor or contact qualification."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,sys,time
from fractions import Fraction as Q
from functools import lru_cache
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));B=Path('../grid1000');m=sys.argv[1];D=B/f'part90-guarded-{m}';O=Path('../contact1000');R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest()
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');F0=rd('faces').astype(int);labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels'];grp=np.where(labels==9,0,labels)
q=json.load(open(D/'receipt.json'));V=np.fromfile(D/f'{m}-decoded.bin','<f8').reshape(-1,3);F=np.fromfile(D/f'{m}-faces.bin','<u4').reshape(-1,3);parents=np.fromfile(D/f'{m}-parents.bin','<u4');assert H(V.tobytes())==q['decodedSHA']and H(F.tobytes())==q['facesSHA']and H(parents.tobytes())==q['parentSHA']
src=(Path('research/pec_three_exact_contact1230.py')).read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def e(v):return tuple(Q.from_float(float(x))for x in v)
@lru_cache(None)
def v(i):return e(V[i])
@lru_cache(None)
def x(i):return e(X0[i])
def sparent(i,j):return classifyQ([x(int(k))for k in F0[i]],[x(int(k))for k in F0[j]])[0]
part=grp[F0[parents,0]];r=[]
a=D/f'{m}-self-pairs.u32';meta=json.loads(subprocess.check_output([str(O/'strict-triangle-f641600'),str(D/f'{m}-decoded.bin'),str(D/f'{m}-faces.bin'),'self',str(a)],text=True));pairs=np.fromfile(a,'<u4').reshape(-1,2);assert len(pairs)==meta['exactCandidates']
# First inspect inter-component contacts: genuine coupled-chart risk.
mask=part[pairs[:,0]]!=part[pairs[:,1]];p0=pairs[mask];w=[];checked=0;seen=set()
for i,j in p0[:200000]:
 pi,pj=int(parents[i]),int(parents[j]);k=tuple(sorted((pi,pj)))
 if k in seen:continue
 t,_=classifyQ([v(int(k0))for k0 in F[i]],[v(int(k0))for k0 in F[j]]);checked+=1
 if t in ('separated','degenerate'):continue
 s=sparent(pi,pj)
 if s!='separated':continue
 seen.add(k);w.append({'child':[int(i),int(j)],'parents':[pi,pj],'group':[int(part[i]),int(part[j])],'sourceParents':'separated','actual':t})
 if len(w)>=5:break
r.append({'pair':'nativeIntergroup','broad':meta,'broadIntergroup':len(p0),'exactPairsChecked':checked,'newParentWitnesses':w,'complete':False})
print(m,'native witnesses',len(w),'checked',checked,'broad',len(p0),flush=True)
# One close existing stock muscle is enough to diagnose coupling; never
# extrapolate the sample to all 16 muscles. All stock input hashes exact.
sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==90)
for k in ['v58Serratus','v59TrapLower','v60DeltPost']:
 rec=next(x for x in sr['source']if x['id']==k)
 def readf(p,r,dtype):
  b=(p/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
 xf=readf(R/'reference',rec['files']['rest'],'<f4');gf=readf(R/'reference',rec['files']['faces'],'<u4');yf=readf(R,pose['files'][k],'<f4')
 dest=D/f'{m}-{k}-pairs.u32';f=R/'reference'/rec['files']['faces']['name'];vfile=R/pose['files'][k]['name'];meta=json.loads(subprocess.check_output([str(O/'strict-triangle-mixed1600'),str(D/f'{m}-decoded.bin'),str(D/f'{m}-faces.bin'),str(vfile),str(f),str(dest)],text=True));pairs=np.fromfile(dest,'<u4').reshape(-1,2);assert len(pairs)==meta['exactCandidates']
 @lru_cache(None)
 def xv(i):return e(xf[i])
 @lru_cache(None)
 def yv(i):return e(yf[i])
 seen=set();w=[];checked=0
 for i,j in pairs[:200000]:
  pi=int(parents[i]);k0=pi,int(j)
  if k0 in seen:continue
  t,_=classifyQ([v(int(k0))for k0 in F[i]],[yv(int(k0))for k0 in gf[j]]);checked+=1
  if t in ('separated','degenerate'):continue
  s,_=classifyQ([x(int(k0))for k0 in F0[pi]],[xv(int(k0))for k0 in gf[j]])
  if s!='separated':continue
  seen.add(k0);w.append({'child':[int(i),int(j)],'parents':[pi,int(j)],'sourceParents':'separated','actual':t})
  if len(w)>=3:break
 r.append({'pair':k,'broad':meta,'exactPairsChecked':checked,'newParentWitnesses':w,'complete':False});print(m,k,'witnesses',len(w),'checked',checked,flush=True)
z={'scope':__doc__,'mode':m,'positionSHA':q['decodedSHA'],'facesSHA':q['facesSHA'],'rows':r,'releaseReady':False};(D/'necessary-contact.json').write_text(json.dumps(z,indent=2))
