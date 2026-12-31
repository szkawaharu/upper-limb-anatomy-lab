"""Independent exact rational same-component self contacts of encoded
high/low mesh, including every conservative broad-pair candidate.
Compare original conforming child source and original parent contact.
Shared index adjacent faces excluded; other components/bones/full body
are separate gates. No release claim."""
from pathlib import Path
import json,gzip,hashlib,sys,numpy as np,subprocess
from fractions import Fraction as Q
from functools import lru_cache
H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);fp=Path(sys.argv[1]);z=np.load(fp);c=int(sys.argv[2]);D=Path('../grid0700')/(fp.stem+'-part');r=json.load(open(D/'receipt.json'));groups=r.get('sourceGroups',[c]);assert c in groups and r['group']==c;key='-'.join(map(str,groups))
assert not r['edgeViolations']and not r['areaViolations']and r['ownerFloat32Exact']
def raw(n,t,h,dim):
 b=(D/(n+'.bin')).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,dim)
lock=D/'self0730.lock';import time,atexit
for k in range(1000):
 try:lock.mkdir();break
 except FileExistsError:time.sleep(1)
else:raise RuntimeError('self audit lock not released')
atexit.register(lock.rmdir)
Y=raw('decoded','<f8','decodedSHA',3);F=raw('faces','<u4','facesSHA',3);pa=raw('parents','<u4','globalParentsSHA',1).ravel()
if (D/'self-exact-0700.json').exists():
 old=json.load(open(D/'self-exact-0700.json'));assert old['fieldSHA']==r['fieldSHA'] and old['facesSHA']==r['facesSHA'] and old['decodedSHA']==r['decodedSHA'];print('VERIFIED SELF-AUDIT REUSE',D,flush=True);sys.exit(0)
part=Path('../grid0700')/('component-source-g'+key+'-h'+str(float(z['step']))+'-'+H(z['lo'].tobytes())[:12])
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'))
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X=rd('sourceFloat32');F0=rd('faces');I=z['sourceIndices'];N=len(I);pr=json.load(open(part/'component-source-partition16-1000.json'));b=(part/'component-source-partition16-1000-exact.json.gz').read_bytes();assert H(b)==pr['exactCoordinatesGzipSHA'];new=json.loads(gzip.decompress(b));assert N+len(new)==len(Y)
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
@lru_cache(None)
def sy(i):return tuple(Q.from_float(float(x))for x in Y[i])
@lru_cache(None)
def sx(i):return tuple(Q.from_float(float(x))/S for x in X[I[i]])if i<N else tuple(Q(x)for x in new[i-N])
@lru_cache(None)
def sourceParent(p):
 return [tuple(Q.from_float(float(x))/S for x in X[i])for i in F0[p]]
out=D/'self-exact-broad.u32';broad=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f640700',str(D/'decoded.bin'),str(D/'faces.bin'),'self',str(out)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==broad['exactCandidates']
newChild=[];newParent=set();unresolved=0;contacts=0;sourceExisting=0;parentCache={}
for i,j in pairs:
 i,j=int(i),int(j);a,k=classifyQ([sy(int(x))for x in F[i]],[sy(int(x))for x in F[j]])
 if a=='separated':continue
 if a=='degenerate':unresolved+=1;continue
 contacts+=1
 b,_=classifyQ([sx(int(x))for x in F[i]],[sx(int(x))for x in F[j]])
 if b=='degenerate':unresolved+=1
 elif b=='separated':newChild.append((i,j))
 else:sourceExisting+=1
 key=tuple(sorted((int(pa[i]),int(pa[j]))))
 if key not in parentCache:parentCache[key]=classifyQ(sourceParent(key[0]),sourceParent(key[1]))[0]
 if parentCache[key]=='separated':newParent.add(key)
 if parentCache[key]=='degenerate':unresolved+=1
q=dict(scope=__doc__,group=c,sourceGroups=groups,mode=r['mode'],fieldSHA=r['fieldSHA'],decodedSHA=r['decodedSHA'],facesSHA=r['facesSHA'],broad=broad,actualContactChildren=contacts,sourceExistingChildren=sourceExisting,newSourceSeparatedChildren=len(newChild),newSourceSeparatedParents=len(newParent),unresolved=unresolved,childExamples=newChild[:25],parentExamples=sorted(newParent)[:25],releaseReady=False)
(D/'self-exact-0700.json').write_text(json.dumps(q,indent=2));print(q,flush=True)
