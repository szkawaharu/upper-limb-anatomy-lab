"""High135 actual decoded native trap: exact original-source-separated
parent contact audit against all other 16 stock muscles and nonadjacent
self. Compare historical raw F32 cut via same original source identity;
no acceptance from total decrease. Shared-feature check separate."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,gzip,sys,time
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
D=Path('../grid1400');R=Path('/tmp/stock-component1000');P=D/'trap';H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
r=json.load(open(P/'trap-compare-manifest.json'));X0=np.fromfile(P/'trap-rest-mm.f64','<f8').reshape(-1,3);F0=np.fromfile(P/'trap-faces.u32','<u4').reshape(-1,3);assert H(X0.tobytes())==r['sourceRestSHA']and H(F0.tobytes())==r['facesSHA'];sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135)
label=sys.argv[1]
if label=='old-cut':
 O=D/'trap-extra';old=np.fromfile(O/'ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3);A=old.astype('<f8');FA=F0;PA=np.arange(len(FA));ap=D/'old-cut1400.f64';A.tofile(ap);af=P/'trap-faces.u32'
else:
 O=D/(label+'-part');q=json.load(open(O/'receipt.json'));assert q['edgeViolations']==q['areaViolations']==0 and q['ownerFloat32Exact']and not q['sourceRoundedDegenerateFaces']and not q['posedRoundedDegenerateFaces'];ap=O/'trap-decoded.bin';af=O/'trap-faces.bin';A=np.fromfile(ap,'<f8').reshape(-1,3);FA=np.fromfile(af,'<u4').reshape(-1,3);PA=np.fromfile(O/'trap-parents.bin','<u4');assert H(A.tobytes())==q['decodedSHA']and H(FA.tobytes())==q['facesSHA']and H(PA.tobytes())==q['parentSHA']
source=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(source[source.index('def add('):source.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def e(v):return tuple(Q.from_float(float(x))for x in v)
@lru_cache(None)
def trap0(i):return tuple(Q.from_float(float(x))*S for x in X0[i])
def getstock(k):
 rec=next(a for a in sr['source']if a['id']==k)
 def ld(p,a,dtype):
  b=(p/a['name']).read_bytes();assert H(b)==a['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
 return ld(R/'reference',rec['files']['rest'],'<f4'),ld(R,pose['files'][k],'<f4'),ld(R/'reference',rec['files']['faces'],'<u4'),R/pose['files'][k]['name'],R/'reference'/rec['files']['faces']['name']
def run(k):
 ts=time.time()
 if k=='self':
  B=A;FB=FA;PB=PA;G0=F0;B0=X0;cmd=[str(Path('../contact1000/strict-triangle-f641600')),str(ap),str(af),'self']
 else:
  B0,B,FB,bp,bf=getstock(k);PB=np.arange(len(FB));G0=FB;cmd=[str(Path('../contact1000/strict-triangle-mixed1600')),str(ap),str(af),str(bp),str(bf)]
 out=D/(label+'-'+k+'-pairs.u32');broad=json.loads(subprocess.check_output([*cmd,str(out)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==broad['exactCandidates']
 @lru_cache(None)
 def a(i):return e(A[i])
 @lru_cache(None)
 def b(i):return e(B[i])
 @lru_cache(None)
 def b0(i):return trap0(i)if k=='self'else e(B0[i])
 @lru_cache(None)
 def orig(p,q):return classifyQ([trap0(int(v))for v in F0[p]],[b0(int(v))for v in G0[q]])[0]
 w={};ct=Counter();old=0;new=0;unc=0
 for i,j in pairs:
  i,j=int(i),int(j);p,q=int(PA[i]),int(PB[j]);r0,_=classifyQ([a(int(v))for v in FA[i]],[b(int(v))for v in FB[j]]);ct[r0]+=1
  if r0=='separated':continue
  if r0=='degenerate':unc+=1;continue
  s=orig(p,q)
  if s=='degenerate':unc+=1;continue
  if s!='separated':old+=1;continue
  new+=1;key=(min(p,q),max(p,q))if k=='self'else(p,q)
  if key not in w:w[key]={'parentA':key[0],'parentB':key[1],'childA':i,'childB':j,'actualType':r0}
 q={'label':label,'neighbor':k,'broad':broad,'actualClassifications':dict(ct),'newSourceSeparatedParentPairs':len(w),'newSourceSeparatedChildPairs':new,'sourceExistingChildPairs':old,'unresolved':unc,'positionASHA':H(A.tobytes()),'positionBSHA':H(B.tobytes()),'faceASHA':H(FA.tobytes()),'faceBSHA':H(FB.tobytes()),'witnesses':list(w.values()),'seconds':time.time()-ts,'releaseReady':False};(D/(label+'-'+k+'-ledger.json.gz')).write_bytes(gzip.compress(json.dumps(q,separators=(',',':')).encode(),mtime=0));print(k,len(w),new,old,unc,round(q['seconds'],1),flush=True);return {k:v for k,v in q.items()if k!='witnesses'}
if __name__=='__main__':
 jobs=['self']+[x['id']for x in sr['source']if x['id']!='v59TrapUpper'];assert len(jobs)==17
 with ProcessPoolExecutor(max_workers=4)as p:rows=list(p.map(run,jobs))
 (D/(label+'-contact-summary.json')).write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':len(rows)==17,'releaseReady':False},indent=2))
