"""Exact original-source-separated parent audit for a middle trapezius
field against the actual displayed split upper/deltoid and stock remaining
muscles at the measured three rigs. Identical neighbors deduplicated.
None of this is dynamic/clinical/release acceptance."""
from pathlib import Path
import json,gzip,hashlib,subprocess,time,sys,numpy as np
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
D=Path('../grid1400');G=Path('../grid0300');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];P=D/(tag+'-part');base=json.load(open(P/'receipt.json'));O=G/(tag+'-actual-audit');O.mkdir(exist_ok=True);neighbors=json.load(open('../grid0130/nine-B-middle-neighbors0130.json'));ns={r['id']:{**r,'angles':[135.]} for r in neighbors['neighbors']if 135 in r['angles']}
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def rd(p,t,h,dim=3):
 b=p.read_bytes();assert H(b)==h,(p,h,H(b));return np.frombuffer(b,t).reshape(-1,dim)
class Mesh:
 def __init__(self,k):
  self.key=k
  if k=='self':
   self.k='v59TrapMiddle';self.ap=P/'middle-decoded.bin';self.af=P/'middle-faces.bin';self.A=rd(self.ap,'<f8',base['decodedSHA']);self.F=rd(self.af,'<u4',base['facesSHA']);self.P=rd(P/'middle-parents.bin','<u4',base['parentSHA'],1).ravel();self.X=rd(P/'middle-source-original.bin','<f8',base['sourceAtlasSHA']);self.F0=rd(P/'middle-source-faces.bin','<u4',base['sourceFacesSHA']);self.units='atlas';self.angles=[135.]
  else:
   r=ns[k];self.k=r['muscle'];f=r['files'];self.ap=Path(f['positions']['path']);self.af=Path(f['faces']['path'])
   def read(key,dim=3):q=f[key];return rd(Path(q['path']),q['dtype'],q['hash'],dim)
   self.A=read('positions');self.F=read('faces');self.P=read('parents',1).ravel();self.X=read('source');self.F0=read('source-faces');self.units=r['sourceUnits'];self.angles=r['angles']
 @lru_cache(None)
 def a(self,i):return tuple(Q.from_float(float(v))for v in self.A[i])
 @lru_cache(None)
 def x(self,i):
  a,b,c=[Q.from_float(float(v))for v in self.X[i]]
  if self.units=='atlas':return (-(a+14)*S,Q(17,10)+(c-1341)*S,(b+72)*S+Q(2,25))
  if self.units=='mm':return (a*S,b*S,c*S)
  return (a,b,c)
def run(key):
 A=Mesh('self');B=A if key=='self'else Mesh(key);p=O/(key+'-pairs.u32');t=time.time()
 binary='../contact1000/strict-triangle-f641600' if B.A.dtype.itemsize==8 else '../contact1000/strict-triangle-mixed1600';cmd=[binary,str(A.ap),str(A.af),'self']if key=='self'else [binary,str(A.ap),str(A.af),str(B.ap),str(B.af)]
 d=json.loads(subprocess.check_output([*cmd,str(p)],text=True));pairs=np.fromfile(p,'<u4').reshape(-1,2);assert len(pairs)==d['exactCandidates'];w={};old=0;un=0;c=Counter()
 @lru_cache(None)
 def orig(a,b):return classifyQ([A.x(int(v))for v in A.F0[a]],[B.x(int(v))for v in B.F0[b]])[0]
 for i,j in pairs:
  i,j=int(i),int(j);a,b=int(A.P[i]),int(B.P[j]);kind,_=classifyQ([A.a(int(v))for v in A.F[i]],[B.a(int(v))for v in B.F[j]]);c[kind]+=1
  if kind=='separated':continue
  if kind=='degenerate':un+=1;continue
  s=orig(a,b)
  if s=='degenerate':un+=1;continue
  if s!='separated':old+=1;continue
  k=(min(a,b),max(a,b))if key=='self'else(a,b)
  if k not in w:w[k]=dict(parentA=k[0],parentB=k[1],childA=i,childB=j,kind=kind)
 row=dict(A=A.k,B=B.k,key=key,angles=B.angles,broad=d,classes=dict(c),oldSourceChildPairs=old,newSourceSeparatedParentPairs=len(w),unresolved=un,positionASHA=H(A.A.tobytes()),positionBSHA=H(B.A.tobytes()),witnesses=list(w.values()),seconds=time.time()-t)
 (O/(key+'-ledger.json.gz')).write_bytes(gzip.compress(json.dumps(row,separators=(',',':')).encode(),mtime=0));print(key,B.angles,len(w),un,round(row['seconds'],2),flush=True);return {k:v for k,v in row.items()if k!='witnesses'}
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(run,['self']+list(ns)))
 out=dict(scope=__doc__,candidate=tag,rows=rows,perAngle=[dict(angle=a,external=sum(r['newSourceSeparatedParentPairs']for r in rows if r['key']!='self'and a in r['angles']),unresolved=sum(r['unresolved']for r in rows if a in r['angles']))for a in [135.]],internal=rows[0]['newSourceSeparatedParentPairs'],releaseReady=False)
 (G/(tag+'-audit0100.json')).write_text(json.dumps(out,indent=2))
