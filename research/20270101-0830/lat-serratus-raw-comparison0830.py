"""Exact 135-degree mixed contact comparison on identical raw source serratus parent topology.
Raw lifted stock guide vs independent existing-static-proxy chart, neither accepted.
LAT comparator is the rejected assembled sliding diagnostic, not a validated model."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,sys,time
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
D=Path('research/20270101-0830');P=Path('../grid0830/serratus'); C=Path('../grid0830/serratus135-cpp'); L=Path('../grid0700/full-lat135-mixed0830'); A=Path('/tmp/native-lat-field0200'); M=json.load(open(A/'manifest.json')); sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def rd(k):
 r=M['files'][k];p=A/r['file'];assert sha(p)==r['sha256'];return np.fromfile(p,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');F0=rd('faces');RAW=np.fromfile(P/'rawAtlas.bin','<f8').reshape(-1,3); SF=np.fromfile(P/'faces.bin','<u4').reshape(-1,3); SX=Q(111,20000)
src=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def e(v):return tuple(Q.from_float(float(x))for x in v)
@lru_cache(None)
def sx(i):
 a,b,c=[Q(float(x))for x in RAW[i]];return (-(a+14)*SX,Q(17,10)+(c-1341)*SX,(b+72)*SX+Q(2,25))
def run(mode):
 t0=time.time();V=np.fromfile(L/'decoded.bin','<f8').reshape(-1,3);F=np.fromfile(L/'faces.bin','<u4').reshape(-1,3);pa=np.fromfile(L/'parents.bin','<u4');assert sha(L/'decoded.bin')==json.load(open(L/'receipt.json'))['decodedSHA']
 if mode=='chart':yp=C/'mapped-decoded.bin';fp=C/'cut-faces.bin';pb=np.fromfile(C/'cut-parents.bin','<u4')
 else:yp=P/'guideWorld.bin';fp=P/'faces.bin';pb=np.arange(len(SF))
 Y=np.fromfile(yp,'<f8').reshape(-1,3);G=np.fromfile(fp,'<u4').reshape(-1,3);dest=C/f'lat-serratus-{mode}-pairs.u32'
 meta=json.loads(subprocess.check_output([str(Path('../contact1000/strict-triangle-f640700')),str(L/'decoded.bin'),str(L/'faces.bin'),str(yp),str(fp),str(dest)],text=True));pairs=np.fromfile(dest,'<u4').reshape(-1,2);assert len(pairs)==meta['exactCandidates']
 @lru_cache(None)
 def v(i):return e(V[i])
 @lru_cache(None)
 def x(i):return e(X0[i])
 @lru_cache(None)
 def y(i):return e(Y[i])
 @lru_cache(None)
 def parent(i,j):return classifyQ([x(int(a))for a in F0[i]],[sx(int(a))for a in SF[j]])[0]
 ct=Counter();w=set();old=new=unresolved=0
 for i,j in pairs:
  i,j=int(i),int(j);p,q=int(pa[i]),int(pb[j]);t,_=classifyQ([v(int(a))for a in F[i]],[y(int(a))for a in G[j]]);ct[t]+=1
  if t=='separated':continue
  if t=='degenerate':unresolved+=1;continue
  s=parent(p,q)
  if s=='degenerate':unresolved+=1;continue
  if s!='separated':old+=1;continue
  w.add((p,q));new+=1
 r={'mode':mode,'scope':__doc__,'LATdecodedSHA':sha(L/'decoded.bin'),'serratusPoseSHA':sha(yp),'serratusFacesSHA':sha(fp),'broad':meta,'exactClassifications':dict(ct),'newSourceSeparatedParentPairs':len(w),'newSourceSeparatedChildPairs':new,'sourceExistingChildPairs':old,'unresolved':unresolved,'seconds':time.time()-t0,'releaseReady':False}
 (D/f'lat-serratus-raw-{mode}-contact0830.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
 return r
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=2)as executor:list(executor.map(run,['guide','chart']))
