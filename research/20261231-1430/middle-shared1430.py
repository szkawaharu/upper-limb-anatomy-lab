"""Independent exact shared feature audit of decoded separate middle
trapezius. Compare any non-OK to original canonical exact source."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np,json,gzip,hashlib,sys,time,importlib.util
D=Path('../grid1400');tag=sys.argv[1];O=D/(tag+'-part');P=D/'middle-canonical-partition-h16-p000';stem='middle-canonical-partition1430';r=json.load(open(O/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest();A=np.fromfile(O/'middle-decoded.bin','<f8').reshape(-1,3);F=np.fromfile(O/'middle-faces.bin','<u4').reshape(-1,3);assert H(A.tobytes())==r['decodedSHA']and H(F.tobytes())==r['facesSHA'];S=Q(111,20000);ts=time.time()
sp=importlib.util.spec_from_file_location('shared','../contact1000/exact-shared-f641600.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);pairs=m.pair_list(F);q=m.audit(A,F,pairs);X=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);new=json.loads(gzip.decompress((P/(stem+'-exact.json.gz')).read_bytes()))
@lru_cache(None)
def src(i):
 if i>=len(X):return tuple(Q(x)for x in new[i-len(X)])
 a,b,c=[Q(float(x))for x in X[i]];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
class P0:
 def __getitem__(self,i):return src(int(i))
p=P0()
def norm(f):
 a,b,c=[p[int(v)]for v in f];return m.cross(m.sub(b,a),m.sub(c,a))
w=[]
for t in q['witnesses']:
 i,j=t['pair'];f=tuple(map(int,F[i]));g=tuple(map(int,F[j]));s=m.relation(p,f,g,norm(f),norm(g));w.append({**t,'sourceExactRelation':s,'newSourceSeparatedSharedFeature':s.startswith('ok')})
rec={'scope':__doc__,'mode':tag,'pairs':q['totalPairs'],'counts':q['counts'],'actualNonOK':len(w),'newSourceNonOK':sum(x['newSourceSeparatedSharedFeature']for x in w),'witnesses':w,'seconds':time.time()-ts,'releaseReady':False};(O/'middle-shared1430.json').write_text(json.dumps(rec,indent=2));print(tag,rec['pairs'],rec['actualNonOK'],rec['newSourceNonOK'],flush=True)
