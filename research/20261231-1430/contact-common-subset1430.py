"""Exact rational original-source-separated parent contact audit for all
four common-chart candidates, against each other and thirteen untouched
stock muscles. Source world coordinates are original raw or exact
trap-mm conversion; actual vertices use decoded split high+low."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,gzip,sys,time,itertools
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
D=Path('../grid1400');R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);tag=sys.argv[1];O=D/(tag+'-parts');meta=json.load(open(O/'receipt.json'));assert meta['allShapeAndOwnersPassed'];sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==meta['angle']);ids=[x['id']for x in meta['rows']];allIds=[x['id']for x in sr['source']];stock=[k for k in allIds if k not in ids]
source=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(source[source.index('def add('):source.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def rd(path,t,sha):
 b=path.read_bytes();assert H(b)==sha;return np.frombuffer(b,t)
class Mesh:
 def __init__(self,k):
  self.k=k;self.native=k in ids
  if self.native:
   r=next(x for x in meta['rows']if x['id']==k);self.ap=O/f'{k}-decoded.bin';self.af=O/f'{k}-faces.bin';self.A=rd(self.ap,'<f8',r['decodedSHA']).reshape(-1,3);self.F=rd(self.af,'<u4',r['facesSHA']).reshape(-1,3);self.P=rd(O/f'{k}-parents.bin','<u4',r['parentSHA']);self.X=rd(O/f'{k}-source-original.bin','<f8',r['sourceWorldOrMmSHA']).reshape(-1,3);self.F0=rd(O/f'{k}-source-faces.bin','<u4',r['sourceFacesSHA']).reshape(-1,3);self.units=r['sourceUnits'];self.scale=S if self.units=='mm'else Q(1)
  else:
   r=next(x for x in sr['source']if x['id']==k);self.ap=R/pose['files'][k]['name'];self.af=R/'reference'/r['files']['faces']['name'];self.A=rd(self.ap,'<f4',pose['files'][k]['sha']).reshape(-1,3);self.F=rd(self.af,'<u4',r['files']['faces']['sha']).reshape(-1,3);self.P=np.arange(len(self.F));self.X=rd(R/'reference'/r['files']['rest']['name'],'<f4',r['files']['rest']['sha']).reshape(-1,3);self.F0=self.F;self.scale=Q(1);self.units='world'
 @lru_cache(None)
 def a(self,i):return tuple(Q.from_float(float(x))for x in self.A[i])
 @lru_cache(None)
 def x(self,i):
  a,b,c=[Q.from_float(float(x)) for x in self.X[i]]
  if self.units=='atlas':return (-(a+14)*S,Q(17,10)+(c-1341)*S,(b+72)*S+Q(2,25))
  return tuple(x*self.scale for x in [a,b,c])
def run(job):
 k,l=job;A=Mesh(k);B=A if k==l else Mesh(l);out=O/f'{k}--{l}-pairs.u32';ts=time.time()
 binary='../contact1000/strict-triangle-f641600' if B.native else '../contact1000/strict-triangle-mixed1600';cmd=[binary,str(A.ap),str(A.af),'self'] if k==l else [binary,str(A.ap),str(A.af),str(B.ap),str(B.af)]
 broad=json.loads(subprocess.check_output([*cmd,str(out)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==broad['exactCandidates'];w={};ct=Counter();unc=0;old=0
 @lru_cache(None)
 def origin(p,q):return classifyQ([A.x(int(v))for v in A.F0[p]],[B.x(int(v))for v in B.F0[q]])[0]
 for i,j in pairs:
  i,j=int(i),int(j);p,q=int(A.P[i]),int(B.P[j]);r,_=classifyQ([A.a(int(v))for v in A.F[i]],[B.a(int(v))for v in B.F[j]]);ct[r]+=1
  if r=='separated':continue
  if r=='degenerate':unc+=1;continue
  orig=origin(p,q)
  if orig=='degenerate':unc+=1;continue
  if orig!='separated':old+=1;continue
  key=(min(p,q),max(p,q))if k==l else (p,q)
  if key not in w:w[key]={'parentA':key[0],'parentB':key[1],'childA':i,'childB':j,'kind':r}
 rec={'A':k,'B':l,'bothCommon':B.native,'broad':broad,'classes':dict(ct),'newSourceSeparatedParentPairs':len(w),'sourceExistingChildPairs':old,'unresolved':unc,'positionASHA':H(A.A.tobytes()),'positionBSHA':H(B.A.tobytes()),'faceASHA':H(A.F.tobytes()),'faceBSHA':H(B.F.tobytes()),'seconds':time.time()-ts}
 (O/f'{k}--{l}-ledger.json.gz').write_bytes(gzip.compress(json.dumps({**rec,'witnesses':list(w.values())},separators=(',',':')).encode(),mtime=0));print(k,l,len(w),old,unc,round(rec['seconds'],2),flush=True);return rec
if __name__=='__main__':
 jobs=[(k,k)for k in ids]+list(itertools.combinations(ids,2))+list(itertools.product(ids,stock));assert len(jobs)==62
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(run,jobs))
 (O/'contact-receipt1430.json').write_text(json.dumps({'scope':__doc__,'angle':meta['angle'],'rows':rows,'internalNew':sum(x['newSourceSeparatedParentPairs']for x in rows if x['bothCommon']),'externalNew':sum(x['newSourceSeparatedParentPairs']for x in rows if not x['bothCommon']),'unresolved':sum(x['unresolved']for x in rows),'releaseReady':False},indent=2))
