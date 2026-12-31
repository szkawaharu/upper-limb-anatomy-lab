"""Audit actual displayed split upper/middle trapezius versus actual
corrected deltoid at the three measured poses. Stock-muscle comparison
alone does not certify simultaneous split render geometry. Exact rational
source-separated parent identities, not release or dynamic contact."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,gzip,sys,itertools
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
D=Path('../grid1400');G=Path('../grid0030');P=G/'endpoint-payload';O=G/'actual-split-trap-contact';O.mkdir(exist_ok=True);S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'))
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def rd(p,t,h,dim=3):
 b=p.read_bytes();assert H(b)==h,(p,h,H(b));return np.frombuffer(b,t).reshape(-1,dim)
traprows={}
for k in ['v59TrapUpper','v59TrapMiddle']:
 r=next(x for x in m['rows']if x['kind']==k and x['mode']=='base');hi=rd(P/r['hi'],'<f4',r['highSHA']);lo=rd(P/r['lo'],'<f4',r['lowSHA']);F=rd(P/r['f'],'<u4',r['facesSHA']);V=hi.astype(float)+lo;assert H(V.tobytes())==r['decodedSHA'];V.tofile(O/f'{k}-decoded.bin');F.tofile(O/f'{k}-faces.bin')
 if k=='v59TrapUpper':
  p=Path('../grid1800/upper132-local-h6-1800-source1800');q=np.load(p/'source.npz');old=json.load(open('research/20261231-1800/upper135-local-h6-transfer1800-part-receipt.json'));X=rd(D/'trap/trap-rest-mm.f64','<f8',old['sourceSHA']);F0=rd(D/'trap/trap-faces.u32','<u4',old['sourceFacesSHA']);par=q['parents'];assert np.array_equal(q['faces'],F) and H(q['sourceMm'].tobytes())==old['sourceMmSHA'];units='mm'
 else:
  p=D/'middle-canonical-partition-h4-p000';q=np.load(p/'middle-canonical-partition1430.npz');old=json.load(open('research/20261231-1830/middle-high-a135-h4-1830-nestedguard-localbone1830-dense2-part-receipt.json'));X=rd(D/'middle-canonical1430/rawAtlas.f64','<f8',old['sourceAtlasSHA']);F0=rd(D/'middle-canonical1430/faces.u32','<u4',old['sourceFacesSHA']);par=q['parent'];assert np.array_equal(q['faces'],F);units='atlas'
 assert H(par.tobytes())==old['parentSHA']and np.array_equal(np.unique(par),np.arange(len(F0)));X.tofile(O/f'{k}-source.bin');F0.tofile(O/f'{k}-original-faces.bin');par.tofile(O/f'{k}-parents.bin')
 traprows[k]=dict(decodedSHA=r['decodedSHA'],facesSHA=r['facesSHA'],sourceSHA=H(X.tobytes()),sourceFacesSHA=H(F0.tobytes()),parentSHA=H(par.tobytes()),units=units,childFaces=len(F),originalFaces=len(F0))
(O/'trap-source-identity.json').write_text(json.dumps(traprows,indent=2))
class Mesh:
 def __init__(self,k,tag=None):
  self.k=k
  if k in traprows:
   r=traprows[k];self.ap=O/f'{k}-decoded.bin';self.af=O/f'{k}-faces.bin';self.A=rd(self.ap,'<f8',r['decodedSHA']);self.F=rd(self.af,'<u4',r['facesSHA']);self.P=rd(O/f'{k}-parents.bin','<u4',r['parentSHA'],1).ravel();self.X=rd(O/f'{k}-source.bin','<f8',r['sourceSHA']);self.F0=rd(O/f'{k}-original-faces.bin','<u4',r['sourceFacesSHA']);self.units=r['units']
  else:
   p=D/(tag+'-parts');r=next(x for x in json.load(open(p/'receipt.json'))['rows']if x['id']==k);self.ap=p/f'{k}-decoded.bin';self.af=p/f'{k}-faces.bin';self.A=rd(self.ap,'<f8',r['decodedSHA']);self.F=rd(self.af,'<u4',r['facesSHA']);self.P=rd(p/f'{k}-parents.bin','<u4',r['parentSHA'],1).ravel();self.X=rd(p/f'{k}-source-original.bin','<f8',r['sourceWorldOrMmSHA']);self.F0=rd(p/f'{k}-source-faces.bin','<u4',r['sourceFacesSHA']);self.units=r['sourceUnits']
 @lru_cache(None)
 def a(self,i):return tuple(Q.from_float(float(v))for v in self.A[i])
 @lru_cache(None)
 def x(self,i):
  a,b,c=[Q.from_float(float(v))for v in self.X[i]]
  if self.units=='atlas':return (-(a+14)*S,Q(17,10)+(c-1341)*S,(b+72)*S+Q(2,25))
  if self.units=='mm':return(tuple(v*S for v in [a,b,c]))
  return (a,b,c)
def audit(job):
 tag,k,l=job;A=Mesh(k,tag);B=Mesh(l,tag);name=f'{tag}--{k}--{l}';path=O/(name+'-pairs.u32')
 z=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f641600',str(A.ap),str(A.af),str(B.ap),str(B.af),str(path)],text=True));p=np.fromfile(path,'<u4').reshape(-1,2);assert len(p)==z['exactCandidates'];ct=Counter();w={};old=0;un=0
 @lru_cache(None)
 def source(a,b):return classifyQ([A.x(int(v))for v in A.F0[a]],[B.x(int(v))for v in B.F0[b]])[0]
 for i,j in p:
  i,j=int(i),int(j);a,b=int(A.P[i]),int(B.P[j]);q,_=classifyQ([A.a(int(x))for x in A.F[i]],[B.a(int(x))for x in B.F[j]]);ct[q]+=1
  if q=='separated':continue
  if q=='degenerate':un+=1;continue
  q0=source(a,b)
  if q0=='degenerate':un+=1;continue
  if q0!='separated':old+=1;continue
  if (a,b)not in w:w[(a,b)]=dict(parentA=a,parentB=b,childA=i,childB=j,kind=q)
 row=dict(tag=tag,A=k,B=l,broad=z,classes=dict(ct),oldSourceChildPairs=old,newSourceSeparatedParentPairs=len(w),unresolved=un,positionASHA=H(A.A.tobytes()),positionBSHA=H(B.A.tobytes()),witnesses=list(w.values()))
 (O/(name+'-ledger.json.gz')).write_bytes(gzip.compress(json.dumps(row,separators=(',',':')).encode(),mtime=0));print(tag,k,l,len(w),un,flush=True);return {k:v for k,v in row.items()if k!='witnesses'}
if __name__=='__main__':
 tags=sys.argv[1:] or ['direct-neighbor-postant-guard0000','midpoint-group-opt0030','direct-broad-normal0000']
 jobs=[(t,k,l)for t in tags for k,l in itertools.product(['v60DeltMid','v60DeltPost'],list(traprows))]+[('fixed-common-trap','v59TrapUpper','v59TrapMiddle')]
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(audit,jobs))
 (G/'actual-split-trap-contact0030.json').write_text(json.dumps(dict(scope=__doc__,trapSourceIdentity=traprows,rows=rows,releaseReady=False),indent=2))
