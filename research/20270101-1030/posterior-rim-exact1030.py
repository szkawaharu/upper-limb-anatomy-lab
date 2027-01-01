"""Independent actual encoded stock-native posterior rim audit, same coarse
source faces. No raw material replacement. All fixed source-weight vertex
bytes and unchanged exterior retained. Exact rational triangle pair sets
against stock 16 + upper/middle actual comparison meshes and self.
No candidate with new exact actual contacts is accepted."""
from pathlib import Path
import numpy as np,json,hashlib,sys,gzip,subprocess,time
from fractions import Fraction as Q
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
P=Path('/tmp/stock-midpoint0030');C=Path('../grid1030');R=Path('research/20270101-1030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];D=C/(tag+'-part');D.mkdir(exist_ok=True)
sr=json.load(open(P/'receipt.json'));assert sr==json.load(gzip.open('research/20270101-0030/stock-midpoint-receipt0030.json.gz'));pose=next(x for x in sr['poses']if x['angle']==135);k='v60DeltPost';r=next(x for x in sr['source']if x['id']==k)
def rd(p,q,t,d=3):
 b=(p/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,d)
X=rd(P/'reference',r['files']['rest'],'<f4').astype('f8');F=rd(P/'reference',r['files']['faces'],'<u4');V=rd(P,pose['files'][k],'<f4').astype('f8');w=rd(P/'reference',r['files']['weights'],'<f4',1).ravel();Y=np.fromfile(C/'posterior-source-frame'/(tag+'.mm.f64'),'<f8').reshape(-1,3);assert Y.shape==V.shape
changed=np.any(Y!=V/S,axis=1);fixed=(w==0)|(w==1);assert not (changed&fixed).any()
Z=V.copy();Z[changed]=Y[changed]*S;hi=Z.astype('<f4');lo=(Z-hi.astype('f8')).astype('<f4');Z=hi.astype('f8')+lo.astype('f8');assert np.array_equal(Z[~changed],V[~changed]) and np.array_equal(Z[fixed],V[fixed])
N=lambda x:np.linalg.norm(x,axis=-1)
def metrics(Y):
 x=Y[F];return N(x-x[:,[1,2,0]]),N(np.cross(x[:,1]-x[:,0],x[:,2]-x[:,0]))
e0,a0=metrics(X);e1,a1=metrics(V);e2,a2=metrics(Z);assert(e0>0).all()and(a0>0).all()and(a2>0).all();e1/=e0;e2/=e0;a1/=a0;a2/=a0
loss=lambda x:np.maximum(.5-x,0)+np.maximum(x-2,0)
b0=((e1<.5)|(e1>2)).any(1)|(a1<.5)|(a1>2);b1=((e2<.5)|(e2>2)).any(1)|(a2<.5)|(a2>2);new=int((b1&~b0).sum());worse=int((((loss(e2)>loss(e1)+1e-6).any(1))|(loss(a2)>loss(a1)+1e-6)).sum())
for name,a in [('baseline',V),('candidate',Z),('post-hi',hi),('post-lo',lo),('post-faces',F),('source',X)]:a.tofile(D/(name+'.bin'))
receipt=dict(scope=__doc__,tag=tag,kind=k,sourceFaces=len(F),vertices=len(V),sourceSHA=H(X.tobytes()),highSHA=H(hi.tobytes()),lowSHA=H(lo.tobytes()),decodedSHA=H(Z.tobytes()),facesSHA=H(F.tobytes()),baselineSHA=H(V.tobytes()),fixedOwnerVertices=int(fixed.sum()),ownerByteIdentical=True,unchangedExterior=int((~changed).sum()),changedVertices=int(changed.sum()),maxVertexShiftMm=float(N(Z-V).max()/S),baselineBadFaces=int(b0.sum()),candidateBadFaces=int(b1.sum()),newBadFaces=new,worsenedAdverseFaces=worse,releaseReady=False)
(D/'part-receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
assert not new and not worse
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
neighbors={}
for x in sr['source']:
 n=x['id']
 if n==k:continue
 A=rd(P,pose['files'][n],'<f4').astype('f8');J=rd(P/'reference',x['files']['faces'],'<u4');ap=D/(n+'-pos.f64');af=D/(n+'-faces.u32');A.tofile(ap);J.tofile(af);neighbors[n]=(ap,af)
mp=C/'middle-ci/payload';m=json.load(open(mp/'manifest.json'));assert m==json.load(open('research/20270101-1000/middle-shoulder-payload-manifest1000.json'))
for row in [x for x in m['rows']if (x['kind'],x['mode'])in [('v59TrapUpper','lip100135'),('v59TrapMiddle','raw135')]]:
 def read(k,h,t):b=(mp/row[k]).read_bytes();assert H(b)==row[h];return np.frombuffer(b,t).reshape(-1,3)
 A=read('hi','highSHA','<f4').astype('f8')+read('lo','lowSHA','<f4').astype('f8');assert H(A.tobytes())==row['decodedSHA'];J=read('f','facesSHA','<u4');n=row['kind']+'-candidate';ap=D/(n+'-pos.f64');af=D/(n+'-faces.u32');A.tofile(ap);J.tofile(af);neighbors[n]=(ap,af)
def check(n):
 ts=time.time();B=None if n=='self'else np.fromfile(neighbors[n][0],'<f8').reshape(-1,3);J=F if n=='self'else np.fromfile(neighbors[n][1],'<u4').reshape(-1,3);out=[]
 for name,A in [('baseline',V),('candidate',Z)]:
  ap=D/(name+'.bin');af=D/'post-faces.bin';dst=D/(name+'-'+n+'-broad.u32');cmd=['../contact1000/strict-triangle-f641600',str(ap),str(af)]+(['self']if n=='self'else list(map(str,neighbors[n])))+[str(dst)];q=json.loads(subprocess.check_output(cmd,text=True));pairs=np.fromfile(dst,'<u4').reshape(-1,2);assert len(pairs)==q['exactCandidates'];target=A if n=='self'else B
  @lru_cache(None)
  def x(i):return tuple(Q.from_float(float(x))for x in A[i])
  @lru_cache(None)
  def y(i):return tuple(Q.from_float(float(x))for x in target[i])
  found=set();unc=0
  for i,j in pairs:
   i,j=int(i),int(j);t,_=classifyQ([x(int(v))for v in F[i]],[y(int(v))for v in J[j]])
   if t=='degenerate':unc+=1
   elif t!='separated':found.add((i,j))
  out.append((found,unc,q))
 a,ua,qa=out[0];b,ub,qb=out[1];row=dict(key=n,baseline=len(a),candidate=len(b),newActualPairs=len(b-a),lostActualPairs=len(a-b),baselineUnresolved=ua,candidateUnresolved=ub,baselineBroad=qa,candidateBroad=qb,newExamples=sorted(b-a)[:10],seconds=time.time()-ts);print(n,len(a),len(b),len(b-a),ub,flush=True);return row
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=3)as e:rows=list(e.map(check,['self']+list(neighbors)))
 q=dict(scope=__doc__,tag=tag,receipt=receipt,rows=rows,totalNewActualPairs=sum(x['newActualPairs']for x in rows),totalLostActualPairs=sum(x['lostActualPairs']for x in rows),unresolved=sum(x['candidateUnresolved']for x in rows),releaseReady=False);(R/(tag+'-exact-contact.json')).write_text(json.dumps(q,indent=2));print(q['totalNewActualPairs'],q['unresolved'],flush=True)
