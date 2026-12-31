"""Measured135 exact raw serratus chart self/other stock muscle audit.
Existing owner proxies, no new scapular owner, exact canonical raw source.
Compare source-separated parent-pair counts, not cross-tessellation child counts."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,time,sys
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
D=Path('research/20270101-0830');P=Path('../grid0830/serratus'); C=Path('../grid0830/serratus135-cpp');R=Path('/tmp/stock-broad0300');sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();RAW=np.fromfile(P/'rawAtlas.bin','<f8').reshape(-1,3);SF=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);SX=Q(111,20000)
src=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def e(v):return tuple(Q.from_float(float(x))for x in v)
@lru_cache(None)
def sx(i):
 a,b,c=[Q(float(x))for x in RAW[i]];return (-(a+14)*SX,Q(17,10)+(c-1341)*SX,(b+72)*SX+Q(2,25))
def run(job):
 mode,k=job;t0=time.time()
 if mode=='chart':vp=C/'mapped-decoded.bin';fp=C/'cut-faces.bin';pa=np.fromfile(C/'cut-parents.bin','<u4')
 else:vp=P/'guideWorld.bin';fp=P/'faces.bin';pa=np.arange(len(SF))
 V=np.fromfile(vp,'<f8').reshape(-1,3);F=np.fromfile(fp,'<u4').reshape(-1,3)
 dest=C/f'serratus-{mode}-{k}-pairs.u32'
 if k=='self':Y=V;G=F;pb=pa;sourceF=SF;cmd=[str(Path('../contact1000/strict-triangle-f640700')),str(vp),str(fp),'self',str(dest)]
 else:
  rec=next(x for x in sr['source']if x['id']==k)
  def readf(p,r,dtype):
   f=p/r['name'];assert sha(f)==r['sha'];return np.fromfile(f,dtype).reshape(-1,3),f
  X,xf=readf(R/'reference',rec['files']['rest'],'<f4');G,gf=readf(R/'reference',rec['files']['faces'],'<u4');Y,yf=readf(R,pose['files'][k],'<f4');yp=C/f'{k}-pose-f64.bin'
  pb=np.arange(len(G));sourceF=G;cmd=[str(Path('../contact1000/strict-triangle-f640700')),str(vp),str(fp),str(yp),str(gf),str(dest)]
 meta=json.loads(subprocess.check_output(cmd,text=True));pairs=np.fromfile(dest,'<u4').reshape(-1,2);assert len(pairs)==meta['exactCandidates']
 @lru_cache(None)
 def v(i):return e(V[i])
 @lru_cache(None)
 def y(i):return e(Y[i])
 @lru_cache(None)
 def t(i):return sx(i) if k=='self' else e(X[i])
 @lru_cache(None)
 def parent(i,j):return classifyQ([sx(int(a))for a in SF[i]],[t(int(a))for a in sourceF[j]])[0]
 ct=Counter();w=set();old=new=unresolved=0
 for i,j in pairs:
  i,j=int(i),int(j);p,q=int(pa[i]),int(pb[j]);kind,_=classifyQ([v(int(a))for a in F[i]],[y(int(a))for a in G[j]]);ct[kind]+=1
  if kind=='separated':continue
  if kind=='degenerate':unresolved+=1;continue
  s=parent(p,q)
  if s=='degenerate':unresolved+=1;continue
  if s!='separated':old+=1;continue
  w.add((p,q));new+=1
 r={'mode':mode,'neighbor':k,'scope':__doc__,'serratusPoseSHA':sha(vp),'serratusFacesSHA':sha(fp),'broad':meta,'exactClassifications':dict(ct),'newSourceSeparatedParentPairs':len(w),'newSourceSeparatedChildPairs':new,'sourceExistingChildPairs':old,'unresolved':unresolved,'seconds':time.time()-t0,'releaseReady':False}
 print(mode,k,len(w),new,old,unresolved,round(r['seconds'],1),flush=True);return r
if __name__=='__main__':
 for rec in sr['source']:
  k=rec['id']
  if k not in ['v58Serratus','v59Lat']:
   f=R/pose['files'][k]['name'];assert sha(f)==pose['files'][k]['sha'];np.fromfile(f,'<f4').astype('<f8').tofile(C/f'{k}-pose-f64.bin')
 names=['self']+[x['id'] for x in sr['source'] if x['id'] not in ['v58Serratus','v59Lat']];jobs=[(mode,k) for mode in ['chart','guide'] for k in names];rows=[]
 with ProcessPoolExecutor(max_workers=4)as ex:
  for r in ex.map(run,jobs):
   rows.append(r);(D/'serratus135-self-neighbors0830.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':len(rows)==len(jobs),'releaseReady':False},indent=2))
