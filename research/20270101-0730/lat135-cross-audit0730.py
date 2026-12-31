"""Source-separated original parent and conforming-child contacts across
two exact, independently material-certified LAT components in same
measured135° rig. Cross-domain interactions are not certified by
component-local monotonicity. Compare all conservative broad candidates;
other components/muscles/bones still separate. No release claim."""
import json,gzip,hashlib,numpy as np,sys,subprocess
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);A,B,O=map(Path,sys.argv[1:]);O.mkdir(exist_ok=True,parents=True)
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'))
def rd(k):
 a=M['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32');F0=rd('faces')
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
class Part:
 def __init__(self,D):
  self.D=D;self.r=r=json.load(open(D/'receipt.json'));assert not r['edgeViolations'] and not r['areaViolations'] and r['ownerFloat32Exact']
  def read(n,t,h,d):
   b=(D/(n+'.bin')).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,d)
  self.Y=read('decoded','<f8','decodedSHA',3);self.F=read('faces','<u4','facesSHA',3);self.pa=read('parents','<u4','globalParentsSHA',1).ravel();p=D.with_name(D.name[:-5]+'.npz');z=np.load(p);assert H(z['field'].tobytes())==r['fieldSHA'];c=r['group'];groups=r.get('sourceGroups',[c]);key='-'.join(map(str,groups));part=D.parent/('component-source-g'+key+'-h'+str(float(z['step']))+'-'+H(z['lo'].tobytes())[:12]);pr=json.load(open(part/'component-source-partition16-1000.json'));b=(part/'component-source-partition16-1000-exact.json.gz').read_bytes();assert H(b)==pr['exactCoordinatesGzipSHA'];self.new=json.loads(gzip.decompress(b));self.I=z['sourceIndices'];self.N=len(self.I);assert self.N+len(self.new)==len(self.Y)
 @lru_cache(None)
 def y(self,i):return tuple(Q.from_float(float(x))for x in self.Y[i])
 @lru_cache(None)
 def x(self,i):return tuple(Q.from_float(float(x))/S for x in X[self.I[i]])if i<self.N else tuple(Q(x)for x in self.new[i-self.N])
p,q=Part(A),Part(B);assert set(p.r.get('sourceGroups',[p.r['group']])).isdisjoint(q.r.get('sourceGroups',[q.r['group']])) and (p.r['mode']==q.r['mode'] or (0 in p.r.get('sourceGroups',[p.r['group']]) and set(p.r.get('sourceGroups',[p.r['group']])).issubset(range(7)) and p.r['mode']=='fixed'))
@lru_cache(None)
def sourceParent(k):return [tuple(Q.from_float(float(x))/S for x in X[i])for i in F0[k]]
out=O/'broad.u32';broad=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f640700',str(A/'decoded.bin'),str(A/'faces.bin'),str(B/'decoded.bin'),str(B/'faces.bin'),str(out)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==broad['exactCandidates']
newChild=[];newParent=set();allParent=set();unresolved=0;contacts=0;existing=0;pc={}
for i,j in pairs:
 i,j=int(i),int(j);z,_=classifyQ([p.y(int(k))for k in p.F[i]],[q.y(int(k))for k in q.F[j]])
 if z=='separated':continue
 if z=='degenerate':unresolved+=1;continue
 contacts+=1;k=(int(p.pa[i]),int(q.pa[j]));allParent.add(k)
 if k not in pc:pc[k]=classifyQ(sourceParent(k[0]),sourceParent(k[1]))[0]
 if pc[k]=='separated':newParent.add(k)
 if pc[k]=='degenerate':unresolved+=1
 z0,_=classifyQ([p.x(int(k))for k in p.F[i]],[q.x(int(k))for k in q.F[j]])
 if z0=='separated':newChild.append((i,j))
 elif z0=='degenerate':unresolved+=1
 else:existing+=1
r=dict(scope=__doc__,groups=[p.r.get('sourceGroups',[p.r['group']]),q.r.get('sourceGroups',[q.r['group']])],mode=q.r['mode'],broad=broad,actualContactChildren=contacts,actualContactParents=len(allParent),newSourceSeparatedParents=len(newParent),newSourceSeparatedChildren=len(newChild),sourceExistingChildren=existing,unresolved=unresolved,examples=sorted(newParent)[:25],releaseReady=False)
(O/'exact-cross0700.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
