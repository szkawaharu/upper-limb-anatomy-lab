"""Complete exact mixed triangle audit at one actual stock 90-degree pose.
For each of 16 unmodified stock muscles, classify all mixed broad candidates
against the original source parent and stock source triangle. Retain strongest
SAT-oriented witness per newly contacting original triangle pair. Stock pose
is a research comparator, not anatomically certified or release evidence."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,sys,time,gzip,os
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));R=Path('/tmp/stock-component1000');O=Path('../grid1230');H=lambda b:hashlib.sha256(b).hexdigest()
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');F0=rd('faces').astype(int)
src=Path('research/pec_three_exact_contact1230.py').read_text()
exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def e(v):return tuple(Q.from_float(float(x))for x in v)
sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==90);names=[x['id'] for x in sr['source'] if x['id']!='v59Lat'];assert len(names)==16
def axes(A,B):
 a=A[[1,2,0]]-A;b=B[[1,2,0]]-B
 # Include robust face-normal/edge-product SAT axes and in-plane axes for
 # coplanar cases; axes are numerical optimizer proposals only.
 na=np.cross(a[0],a[1]);nb=np.cross(b[0],b[1]);ax=np.asarray([na,nb]+[np.cross(u,v)for u in a for v in b]+[np.cross(na,u)for u in a]+[np.cross(nb,v)for v in b]);norm=np.linalg.norm(ax,axis=1);ax=ax[norm>1e-14]/norm[norm>1e-14,None]
 if not len(ax):return None
 p=A@ax.T;q=B@ax.T;g1=p.max(0)-q.min(0);g2=q.max(0)-p.min(0);i=int(np.argmin(np.r_[g1,g2]));n=ax[i] if i<len(ax)else -ax[i-len(ax)]
 return n.tolist(),max(float(np.r_[g1,g2][i]),0)/.00555
def run(job):
 mode,label,k=job;t0=time.time();D=Path('../grid1200')/(label+'-part');q=json.load(open(D/'receipt.json'))
 V=np.fromfile(D/f'{mode}-decoded.bin','<f8').reshape(-1,3);F=np.fromfile(D/f'{mode}-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(D/f'{mode}-parents.bin','<u4');assert H(V.tobytes())==q['decodedSHA'] and H(F.tobytes())==q['facesSHA'] and H(pa.tobytes())==q['parentSHA']
 rec=next(x for x in sr['source']if x['id']==k)
 def readf(p,r,dtype):
  b=(p/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
 xf=readf(R/'reference',rec['files']['rest'],'<f4');gf=readf(R/'reference',rec['files']['faces'],'<u4');yf=readf(R,pose['files'][k],'<f4')
 dest=O/f'{label}-{k}-pairs.u32';f=R/'reference'/rec['files']['faces']['name'];vfile=R/pose['files'][k]['name'];meta=json.loads(subprocess.check_output([str(Path('../contact1000/strict-triangle-mixed1600')),str(D/f'{mode}-decoded.bin'),str(D/f'{mode}-faces.bin'),str(vfile),str(f),str(dest)],text=True));pairs=np.fromfile(dest,'<u4').reshape(-1,2);assert len(pairs)==meta['exactCandidates']
 @lru_cache(None)
 def v(i):return e(V[i])
 @lru_cache(None)
 def x(i):return e(X0[i])
 @lru_cache(None)
 def xv(i):return e(xf[i])
 @lru_cache(None)
 def yv(i):return e(yf[i])
 @lru_cache(None)
 def parent(i,j):return classifyQ([x(int(a))for a in F0[i]],[xv(int(a))for a in gf[j]])[0]
 ct=Counter();w={};old=0;new=0;unresolved=0
 for i,j in pairs:
  i,j=int(i),int(j);p=int(pa[i]);t,_=classifyQ([v(int(a))for a in F[i]],[yv(int(a))for a in gf[j]]);ct[t]+=1
  if t=='separated':continue
  if t=='degenerate':unresolved+=1;continue
  s=parent(p,j)
  if s=='degenerate':unresolved+=1;continue
  if s!='separated':old+=1;continue
  new+=1;ax=axes(V[F[i]],yf[gf[j]]);key=(p,j);push=None if ax is None else ax[1]
  z={'child':i,'stockFace':j,'parent':p,'childVertices':F[i].tolist(),'stockVertices':gf[j].tolist(),'actualType':t,'axis':None if ax is None else ax[0],'pushMm':push}
  if key not in w or (push or 0)>(w[key]['pushMm'] or 0):w[key]=z
 row={'mode':mode,'label':label,'muscle':k,'decodedSHA':q['decodedSHA'],'fSHA':q['facesSHA'],'stockPoseSHA':pose['files'][k]['sha'],'stockRestSHA':rec['files']['rest']['sha'],'stockFacesSHA':rec['files']['faces']['sha'],'broad':meta,'exactClassifications':dict(ct),'newSourceSeparatedParentPairs':len(w),'newSourceSeparatedChildPairs':new,'sourceExistingChildPairs':old,'unresolved':unresolved,'witnesses':list(w.values()),'seconds':time.time()-t0,'releaseReady':False}
 (O/f'{label}-{k}-ledger.json.gz').write_bytes(gzip.compress(json.dumps(row,separators=(',',':')).encode(),mtime=0));print(mode,k,len(pairs),len(w),new,unresolved,round(row['seconds'],1),flush=True);return{k:v for k,v in row.items()if k!='witnesses'}
if __name__=='__main__':
 prefix=os.getenv('NEIGHBOR_LABEL_PREFIX','commonrefine');weight=os.getenv('NEIGHBOR_LABEL_WEIGHT','2.5');modes=sys.argv[1:] or ['fixed','slide'];jobs=[(m,f'{prefix}-{m}-h12-p000-w{weight}',k)for m in modes for k in names]
 with ProcessPoolExecutor(max_workers=int(os.getenv('NEIGHBOR_WORKERS','5'))) as ex:r=list(ex.map(run,jobs))
 out={'scope':__doc__,'rows':r,'complete':len(r)==len(jobs),'releaseReady':False}
 (O/f'neighbor-summary-{prefix}-w{weight}-1230.json').write_text(json.dumps(out,indent=2))
