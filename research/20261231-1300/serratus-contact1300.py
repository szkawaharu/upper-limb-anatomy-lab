"""Exact mixed LAT / raw serratus and all other stock comparison at
measured 90°. Compare original-source parent triangle contact, not child
counts across tessellation. Also exact self of new serratus. The raw-lift
stock guide (same raw parent source) is diagnostic, not stock visual or
accepted body. Preserve endpoint proxies and true LAT owner points."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,gzip,sys,time
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
P=Path('../grid1300/serratus');O=Path('../grid1300');L=Path('../grid1200');R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'));sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==90)
def rd(k,dtype,shape):
 q=r['files'][k];b=(P/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,dtype).reshape(shape)
S0=rd('sourceWorld','<f8',(-1,3));SF=rd('faces','<u4',(-1,3));proxy=rd('proxyStatic','u1',(-1,)).astype(bool);guide=rd('guideWorld','<f8',(-1,3)).copy();assert np.max(np.abs(guide[proxy]-S0[proxy]),initial=0)<1e-12;guide[proxy]=S0[proxy];gpath=O/'serratus-guide.f64';guide.tofile(gpath);spath=P/'faces.bin'
M=json.load(open('/tmp/native-lat-field0200/manifest.json'));X0=np.fromfile(Path('/tmp/native-lat-field0200')/M['files']['sourceFloat32']['file'],M['files']['sourceFloat32']['dtype']).reshape(-1,3);F0=np.fromfile(Path('/tmp/native-lat-field0200')/M['files']['faces']['file'],M['files']['faces']['dtype']).reshape(-1,3);assert H(X0.tobytes())==M['files']['sourceFloat32']['sha256'] and H(F0.tobytes())==M['files']['faces']['sha256']
label=sys.argv[1] if len(sys.argv)>1 else 'serratus-static-chart-h12';D=O/(label+'-part');q=json.load(open(D/'receipt.json'));assert q['edgeViolations']==q['areaViolations']==0 and q['ownerFloat32Exact']
def load_split(dir,name,q):
 a=dir/f'{name}-decoded.bin';b=dir/f'{name}-faces.bin';c=dir/f'{name}-parents.bin';v=np.fromfile(a,'<f8').reshape(-1,3);f=np.fromfile(b,'<u4').reshape(-1,3);p=np.fromfile(c,'<u4');assert H(v.tobytes())==q['decodedSHA'] and H(f.tobytes())==q['facesSHA'] and H(p.tobytes())==q['parentSHA'];return v,f,p,a,b
S,FS,PS,sa,sb=load_split(D,'serratus',q)
source=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(source[source.index('def add('):source.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def e(v):return tuple(Q.from_float(float(x))for x in v)
def getstock(k):
 rec=next(a for a in sr['source']if a['id']==k)
 def load(p,a,dtype):
  b=(p/a['name']).read_bytes();assert H(b)==a['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
 return load(R/'reference',rec['files']['rest'],'<f4'),load(R,pose['files'][k],'<f4'),load(R/'reference',rec['files']['faces'],'<u4'),R/pose['files'][k]['name'],R/'reference'/rec['files']['faces']['name']
def run(job):
 typ,mode=job;t0=time.time();name=typ+'-'+mode
 if typ=='self':
  A,FA,PA,A0,G0,ap,af=S,FS,PS,S0,SF,sa,sb;B,FB,PB,B0,H0=S,FS,PS,S0,SF;cmd=[str(Path('../contact1000/strict-triangle-f641600')),str(ap),str(af),'self']
 elif typ in ['LAT','guide']:
  p=L/f'commoncoarsecover-{mode}-h12-p000-w5-part';lq=json.load(open(p/'receipt.json'));A,FA,PA,ap,af=load_split(p,mode,lq);A0,G0=X0,F0
  if typ=='LAT':B,FB,PB,bp,bf=S,FS,PS,sa,sb
  else:B,FB,PB,bp,bf=guide,SF,np.arange(len(SF)),gpath,spath
  B0,H0=S0,SF;cmd=[str(Path('../contact1000/strict-triangle-f641600')),str(ap),str(af),str(bp),str(bf)]
 else:
  A,FA,PA,A0,G0,ap,af=S,FS,PS,S0,SF,sa,sb;B0,B,FB,bp,bf=getstock(mode);PB=np.arange(len(FB));H0=FB;cmd=[str(Path('../contact1000/strict-triangle-mixed1600')),str(ap),str(af),str(bp),str(bf)]
 dest=O/(label+'-'+name+'-broad.u32');meta=json.loads(subprocess.check_output([*cmd,str(dest)],text=True));pairs=np.fromfile(dest,'<u4').reshape(-1,2);assert len(pairs)==meta['exactCandidates']
 @lru_cache(None)
 def a(i):return e(A[i])
 @lru_cache(None)
 def b(i):return e(B[i])
 @lru_cache(None)
 def a0(i):return e(A0[i])
 @lru_cache(None)
 def b0(i):return e(B0[i])
 @lru_cache(None)
 def parent(i,j):return classifyQ([a0(int(k))for k in G0[i]],[b0(int(k))for k in H0[j]])[0]
 ct=Counter();old=0;new=0;u=0;w={}
 for i,j in pairs:
  i,j=int(i),int(j);p,k=int(PA[i]),int(PB[j]);t,_=classifyQ([a(int(v))for v in FA[i]],[b(int(v))for v in FB[j]]);ct[t]+=1
  if t=='separated':continue
  if t=='degenerate':u+=1;continue
  s=parent(p,k)
  if s=='degenerate':u+=1;continue
  if s!='separated':old+=1;continue
  new+=1;key=(p,k)
  if key not in w:w[key]={'parentA':p,'parentB':k,'childA':i,'childB':j,'verticesA':FA[i].tolist(),'verticesB':FB[j].tolist(),'actualType':t}
 out={'type':typ,'mode':mode,'label':label,'broad':meta,'actualClassifications':dict(ct),'newSourceSeparatedParentPairs':len(w),'newSourceSeparatedChildPairs':new,'sourceExistingChildPairs':old,'unresolved':u,'positionASHA':H(A.tobytes()),'positionBSHA':H(B.tobytes()),'faceASHA':H(FA.tobytes()),'faceBSHA':H(FB.tobytes()),'witnesses':list(w.values()),'seconds':time.time()-t0,'releaseReady':False}
 (O/(label+'-'+name+'-ledger.json.gz')).write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0));print(name,len(w),new,old,u,round(out['seconds'],1),flush=True);return{k:v for k,v in out.items()if k!='witnesses'}
if __name__=='__main__':
 jobs=[('self','serratus')]+[(typ,m)for typ in ['LAT','guide']for m in ['fixed','slide']]+[('stock',x['id'])for x in sr['source']if x['id'] not in ['v59Lat','v58Serratus']]
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(run,jobs))
 (O/(label+'-contact-summary.json')).write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':len(rows)==20,'releaseReady':False},indent=2))
