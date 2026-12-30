"""Reconstruct the saved research candidate buffers from deduplicated recovery
parts and original source, then check against exact verified candidate SHA.
All original source and pose prefixes must remain byte-identical."""
from pathlib import Path
import json,gzip,hashlib,numpy as np
D=Path('work0430/results');E=Path('/tmp/restore-extra0430');P=Path('/tmp/conform-render0430');R=Path('/tmp/stock-trap0330/reference');B=Path('work0400/results');H=lambda b:hashlib.sha256(b).hexdigest()
ks=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];rows=[]
m=json.load(open(P/'conform-manifest0430.json'))
for k in ks:
 p0=np.fromfile(R/f'{k}-rest.bin','<f4').astype('<f8').reshape(-1,3);n=len(p0)
 g=next(r for r in m['rows']if r['kind']==k and 'refined'in r['modes'])
 x=np.fromfile(E/f'{k}-conform1ear-rest.f64','<f8').reshape(-1,3);y=np.fromfile(P/g['file'],'<f4').reshape(-1,3);f=np.fromfile(P/g['facesFile'],'<u4')
 assert np.array_equal(x[:n],p0);assert H(x.tobytes())==H((D/f'{k}-conform1ear-rest.f64').read_bytes());assert H(y.tobytes())==H((D/f'{k}-conform1ear-posed.f32').read_bytes());assert H(f.tobytes())==H((D/f'{k}-conform1ear-faces.u32').read_bytes())
 # exact dyadic provenance recompute
 p=np.load(E/f'{k}-conform1-provenance.npz');F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);v=p['newBary'];rec=np.sum(p0[F[p['newParent']]]*v[:,:3,None],axis=1)/v[:,3,None];assert np.array_equal(rec,x[n:])
 s=json.loads(gzip.decompress((E/f'{k}-contactsafeq-exact.json.gz').read_bytes()));assert s['originalConformVertices']==len(x)
 from fractions import Fraction
 extra=np.array([[float(Fraction(t))for t in q['exactWorld']]for q in s['sourceExactNew']],dtype='<f8').reshape(-1,3);x1=np.concatenate([x,extra]);y1=np.concatenate([y,np.fromfile(E/f'{k}-contactsafeq-newPosed.f32','<f4').reshape(-1,3)])
 assert H(x1.tobytes())==H((D/f'{k}-contactsafeq-rest.f64').read_bytes());assert H(y1.tobytes())==H((D/f'{k}-contactsafeq-posed.f32').read_bytes());assert H((E/f'{k}-contactsafeq-faces.u32').read_bytes())==H((D/f'{k}-contactsafeq-faces.u32').read_bytes())
 p1=np.fromfile(B/f'{k}-scapcurl-guard-6-4-30.f32','<f4').reshape(-1,3);x2=np.concatenate([p0,np.fromfile(E/f'{k}-scapconformpatch1ear-newRest.f64','<f8').reshape(-1,3)]);y2=np.concatenate([p1,np.fromfile(E/f'{k}-scapconformpatch1ear-newPosed.f32','<f4').reshape(-1,3)])
 assert H(x2.tobytes())==H((D/f'{k}-scapconformpatch1ear-rest.f64').read_bytes());assert H(y2.tobytes())==H((D/f'{k}-scapconformpatch1ear-posed.f32').read_bytes());assert H((E/f'{k}-scapconformpatch1ear-faces.u32').read_bytes())==H((D/f'{k}-scapconformpatch1ear-faces.u32').read_bytes())
 for tag in ['high-x-0-0.25-0.5','high-opt-main']:
  assert H((E/f'{k}-{tag}-135.f32').read_bytes())==H((D/f'{k}-{tag}-135.f32').read_bytes())
 rows.append({'muscle':k,'originalVertexCount':n,'conformVertices':len(x),'contactsafeVertices':len(x1),'scapPatchVertices':len(x2),'exactSourcePoseIndicesRecovery':True})
print(rows);(D/'recovery-proof0430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'allExact':True,'releaseReady':False},indent=2))
