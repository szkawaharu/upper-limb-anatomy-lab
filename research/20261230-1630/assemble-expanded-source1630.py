"""Assemble exact expanded-local source partition with original parent
and compact source registry preserved. Existing vertex bytes and exact
rational coordinates are retained, no source or owner relocation."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from fractions import Fraction as Q
D=Path('work1630');B=Path('work1330/registry0');O=D/'expanded-source';O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
base=np.load(B/'compact-common-partition1200.npz');rec=json.load(open(B/'common-source-partition1200.json'));p=np.load(D/'expanded-local-partition1630.npz');pr=json.load(open(D/'expanded-local-partition1630.json'));assert H(p['faces'].tobytes())==pr['facesSHA']and H(p['parent'].tobytes())==pr['parentsSHA']and H(p['tet'].tobytes())==pr['tetSHA']
F=p['faces'];par=p['parent'];oldF=base['faces'];n0=rec['sourceVertices'];new=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()));add=json.loads(gzip.decompress((D/'expanded-local-partition1630-exact.json.gz').read_bytes()));assert H(json.dumps(new,separators=(',',':')).encode())==rec['exactCoordinatesDecodedSHA'];assert H(gzip.decompress((D/'expanded-local-partition1630-exact.json.gz').read_bytes()))==pr['exactCoordinatesDecodedSHA'];old=np.load(B/'conforming-common-fixed1200-diagnostic.npz')
def f32(q):
 x=np.float32(float(q));a=Q.from_float(float(x))
 if a==q:return x
 y=np.nextafter(x,np.float32(np.inf if a<q else -np.inf),dtype=np.float32);b=Q.from_float(float(y));da,db=abs(q-a),abs(q-b)
 return y if db<da or(db==da and int(y.view(np.uint32))%2==0)else x
fullN=n0+len(new);assert old['source64'].shape[0]==fullN and np.array_equal(old['sourceRound'][base['used']],base['source'])
src64=np.r_[old['source64'],np.asarray([[float(Q(x))for x in r]for r in add])]
srcRound=np.r_[old['sourceRound'],np.asarray([[f32(Q(x)*S)for x in r]for r in add],dtype='<f4')]
used=np.r_[base['used'],np.arange(fullN,fullN+len(add))];X=srcRound[used];assert np.array_equal(X[:len(base['source'])].view('<u4'),base['source'].view('<u4'))
Y={'parent':base['parent'][par],'tet':base['tet'][par],'localTet':p['tet'],'source':X,'used':used}
# all original source parents and vertices remain, existing original
# main tetra tags remain; expanded local affine tags separate.
assert np.unique(Y['parent']).size==227978 and np.array_equal(used[:n0],np.arange(n0))
# Exact source partition output (source parent arrays + actual compact faces)
np.savez_compressed(O/'compact-common-partition1200.npz',faces=F,origin=base['origin'],step=base['step'],sourceShape=base['sourceShape'],**Y)
raw=json.dumps(new+add,separators=(',',':')).encode();gz=gzip.compress(raw,mtime=0);(O/'common-source-partition1200-exact.json.gz').write_bytes(gz)
r={**rec,'scope':'Exact expanded local source partition, previous source registry retained','newVertices':len(new)+len(add),'exactCoordinatesGzipSHA':H(gz),'exactCoordinatesDecodedSHA':H(raw)}
(O/'common-source-partition1200.json').write_text(json.dumps(r,indent=2))
q={'scope':__doc__,'sourceVertices':n0,'previousCompactVertices':len(base['source']),'outputVertices':len(used),'outputFaces':len(F),'parentCoverage':int(np.unique(Y['parent']).size),'newVertices':len(add),'oldChildFaces':len(oldF),'facesSHA':H(F.tobytes()),'parentSHA':H(Y['parent'].tobytes()),'usedSHA':H(used.tobytes()),'sourceSHA':rec['sourceSHA'],'sourceExactSHA':r['exactCoordinatesDecodedSHA'],'oldCompactVerticesBitExact':True,'oldSourceExactPrefix':True,'releaseReady':False}
(O/'compact-common-partition1200.json').write_text(json.dumps(q,indent=2))
for m in ['fixed','slide']:np.savez_compressed(O/f'conforming-common-{m}1200-diagnostic.npz',source64=src64,sourceRound=srcRound)
print(q,flush=True)
