"""Exact middle H2 same-original-parent audit, 16 stock neighbors and same candidate upper trapezius separately. Compare identical re-cut baseline with proposed shoulder patch."""
from pathlib import Path
import json,gzip,hashlib,subprocess,time,sys,numpy as np
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
D=Path('../grid1400');G=Path('../grid1000');R=Path('/tmp/stock-midpoint0030');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];angle=float(sys.argv[2])if len(sys.argv)>2 else 135.;P=D/(tag+'-part');base=json.load(open(P/'receipt.json'));O=G/(tag+'-stock-audit'+(''if angle==135 else '-a'+str(angle)));O.mkdir(exist_ok=True);sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(r for r in sr['poses']if r['angle']==angle)
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def rd(p,t,h,dim=3):
 b=Path(p).read_bytes();assert H(b)==h,(p,h,H(b));return np.frombuffer(b,t).reshape(-1,dim)
class Mesh:
 def __init__(self,k):
  self.k=k
  if k=='self':
   self.ap=P/'middle-decoded.bin';self.af=P/'middle-faces.bin';self.A=rd(self.ap,'<f8',base['decodedSHA']);self.F=rd(self.af,'<u4',base['facesSHA']);self.P=rd(P/'middle-parents.bin','<u4',base['parentSHA'],1).ravel();self.X=rd(P/'middle-source-original.bin','<f8',base['sourceSHA']);self.F0=rd(P/'middle-source-faces.bin','<u4',base['sourceFacesSHA']);self.mm='middle'
  elif k=='upper-candidate':
   B=D/'upper-lip-h6-100-0930-part';r=json.load(open(B/'receipt.json'));self.ap=B/'trap-decoded.bin';self.af=B/'trap-faces.bin';self.A=rd(self.ap,'<f8',r['decodedSHA']);self.F=rd(self.af,'<u4',r['facesSHA']);self.P=rd(B/'trap-parents.bin','<u4',r['parentSHA'],1).ravel();self.X=rd(B/'trap-source-original.bin','<f8',r['sourceSHA']);self.F0=rd(B/'trap-source-faces.bin','<u4',r['sourceFacesSHA']);self.mm=True
  else:
   r=next(x for x in sr['source']if x['id']==k);f=r['files'];p=pose['files'][k];self.ap=R/p['name'];self.af=R/'reference'/f['faces']['name'];self.A=rd(self.ap,'<f4',p['sha']);self.F=rd(self.af,'<u4',f['faces']['sha']);self.P=np.arange(len(self.F));self.X=rd(R/'reference'/f['rest']['name'],'<f4',f['rest']['sha']);self.F0=self.F;self.mm=False
 @lru_cache(None)
 def a(self,i):return tuple(Q.from_float(float(v))for v in self.A[i])
 @lru_cache(None)
 def x(self,i):
  v=tuple(Q.from_float(float(x))for x in self.X[i]);return (-(v[0]+14)*S,Q(17,10)+(v[2]-1341)*S,(v[1]+72)*S+Q(2,25))if self.mm=='middle'else tuple(a*S for a in v)if self.mm else v
def run(key):
 A=Mesh('self');B=A if key=='self'else Mesh(key);p=O/(key+'-pairs.u32');t=time.time()
 binary='../contact1000/strict-triangle-f641600' if B.A.dtype.itemsize==8 else '../contact1000/strict-triangle-mixed1600';cmd=[binary,str(A.ap),str(A.af),'self']if key=='self'else [binary,str(A.ap),str(A.af),str(B.ap),str(B.af)]
 d=json.loads(subprocess.check_output([*cmd,str(p)],text=True));pairs=np.fromfile(p,'<u4').reshape(-1,2);assert len(pairs)==d['exactCandidates'];w=set();old=un=0;c=Counter()
 @lru_cache(None)
 def orig(a,b):return classifyQ([A.x(int(v))for v in A.F0[a]],[B.x(int(v))for v in B.F0[b]])[0]
 for i,j in pairs:
  i,j=int(i),int(j);a,b=int(A.P[i]),int(B.P[j]);kind,_=classifyQ([A.a(int(v))for v in A.F[i]],[B.a(int(v))for v in B.F[j]]);c[kind]+=1
  if kind=='separated':continue
  if kind=='degenerate':un+=1;continue
  s=orig(a,b)
  if s=='degenerate':un+=1;continue
  if s!='separated':old+=1;continue
  w.add(tuple(sorted((a,b)))if key=='self'else(a,b))
 row=dict(key=key,broad=d,classes=dict(c),oldSourceChildPairs=old,newSourceSeparatedParentPairs=len(w),unresolved=un,positionASHA=H(A.A.tobytes()),positionBSHA=H(B.A.tobytes()),pairs=sorted(w),seconds=time.time()-t)
 (O/(key+'-ledger.json.gz')).write_bytes(gzip.compress(json.dumps(row,separators=(',',':')).encode(),mtime=0));print(key,len(w),un,round(row['seconds'],2),flush=True);return {k:v for k,v in row.items()if k!='pairs'}
if __name__=='__main__':
 keys=['self']+[r['id']for r in sr['source']if r['id']!='v59TrapMiddle'];keys+=['upper-candidate'];assert len(keys)==18
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(run,keys))
 out=dict(scope=__doc__,candidate=tag,angle=angle,rows=rows,external=sum(r['newSourceSeparatedParentPairs']for r in rows if r['key'] not in ['self','upper-candidate']),candidateUpperPairs=rows[-1]['newSourceSeparatedParentPairs'],internal=rows[0]['newSourceSeparatedParentPairs'],unresolved=sum(r['unresolved']for r in rows),complete=len(rows)==18,releaseReady=False)
 (O/'summary.json').write_text(json.dumps(out,indent=2))
