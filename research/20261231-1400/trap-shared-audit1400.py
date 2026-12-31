"""Exact shared-feature audit on actual decoded trap source-conforming
mesh. Original source coordinates are exact rational mm; for actual
non-ok witnesses compare the same child topology in exact source.
Nonadjacent self is separate; ideal injectivity not a rounded proof."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np,json,gzip,hashlib,sys,time,importlib.util
D=Path('../grid1400');mode=sys.argv[1];phase=sys.argv[2];h=float(sys.argv[3]);P=D/f'trap-partition-h{h:g}-p{phase}';O=D/(mode+'-part');r=json.load(open(O/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest();A=np.fromfile(O/'trap-decoded.bin','<f8').reshape(-1,3);F=np.fromfile(O/'trap-faces.bin','<u4').reshape(-1,3);assert H(A.tobytes())==r['decodedSHA']and H(F.tobytes())==r['facesSHA']
s=importlib.util.spec_from_file_location('shared','../contact1000/exact-shared-f641600.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m);ts=time.time();pairs=m.pair_list(F);print('shared pairs',len(pairs),flush=True);q=m.audit(A,F,pairs);print('actual shared',q['counts'],len(q['witnesses']),flush=True)
X=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);Z=json.loads(gzip.decompress((P/'trap-source-partition1400-exact.json.gz').read_bytes()))
@lru_cache(None)
def src(i):return tuple(Q(float(v))for v in X[i])if i<len(X)else tuple(Q(x)for x in Z[i-len(X)])
class R:
 def __getitem__(self,i):return src(int(i))
p=R()
def norm(f):
 a,b,c=[p[int(v)]for v in f];return m.cross(m.sub(b,a),m.sub(c,a))
w=[]
for row in q['witnesses']:
 i,j=row['pair'];f=tuple(map(int,F[i]));g=tuple(map(int,F[j]));s=m.relation(p,f,g,norm(f),norm(g));w.append({**row,'sourceExactRelation':s,'newSourceSeparatedSharedFeature':s.startswith('ok')})
o={'scope':__doc__,'mode':mode,'sourceSHA':r['sourceSHA'],'actualDecodedSHA':r['decodedSHA'],'faceSHA':r['facesSHA'],'pairs':q['totalPairs'],'counts':q['counts'],'actualNonOK':len(w),'newSourceNonOK':sum(x['newSourceSeparatedSharedFeature']for x in w),'witnesses':w,'seconds':time.time()-ts,'releaseReady':False};(D/(mode+'-shared1400.json')).write_text(json.dumps(o,indent=2));print({k:v for k,v in o.items()if k!='witnesses'},flush=True)
