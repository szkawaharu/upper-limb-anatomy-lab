"""Revert only independently connected point-encoding components that
introduced an actual source-separated contact, to prior independently
verified strict separated-contact buffer. Preserve all exact-coordinate
seam groups. Recheck required; no acceptance claim."""
from pathlib import Path
import numpy as np,json,gzip,sys,hashlib
from fractions import Fraction as Q
from functools import lru_cache
D=Path('../../work1230/results');B=Path('../../work1230/protected');mode=sys.argv[1];tag='protected-components-'+mode
p=np.load(B/'compact-common-partition1200.npz');F=p['faces'];used=p['used'];srcF32=p['source'];n=json.load(open(B/'common-source-partition1200.json'))['sourceVertices'];S=Q(111,20000);new=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()));X0=srcF32[:n]
V=np.fromfile(D/(tag+'.f32'),'<f4').reshape(-1,3);strict=np.fromfile(D/f'protected-rounded-{mode}.f32','<f4').reshape(-1,3);r=json.load(open(D/(tag+'-rounding.json')));w=json.loads(gzip.decompress((D/(tag+'-recheck-witness.json.gz')).read_bytes()));bad=[x for x in w['newOrIncreased']if x['sourceChild']=='separated'];assert bad
@lru_cache(None)
def src(i):
 j=int(used[i]);return tuple(Q.from_float(float(c))for c in X0[j])if j<n else tuple(Q(x)*S for x in new[j-n])
roots={}
def find(x):
 if x not in roots:roots[x]=x
 if roots[x]!=x:roots[x]=find(roots[x])
 return roots[x]
def union(x,y):
 a,b=find(x),find(y)
 if a!=b:roots[b]=a
ids=set()
for i,j in r['pairs']:
 group=[int(v)for t in [F[i],F[j]]for v in t];ids.update(group);keys=[src(v)for v in group]
 for x in keys[1:]:union(keys[0],x)
badroots={find(src(int(v)))for x in bad for t in [F[x['child'][0]],F[x['child'][1]]]for v in t}
selected=[i for i in ids if find(src(i))in badroots];revert=set()
for i in selected:
 k=src(i);revert.update(int(j)for j in np.flatnonzero(np.all(srcF32==srcF32[i],axis=1))if src(int(j))==k)
ix=np.array(sorted(revert),int);actualChanged=int(np.any(V[ix]!=strict[ix],axis=1).sum());V[ix]=strict[ix]
out={'scope':__doc__,'mode':mode,'newContactWitnesses':bad,'connectedComponentVertexCandidates':len(ix),'actuallyRevertedVertices':actualChanged,'remainingChangesVsStrict':int(np.any(V!=strict,axis=1).sum()),'candidateSHA':hashlib.sha256(V.tobytes()).hexdigest(),'releaseReady':False}
(D/f'protected-rollback-{mode}.f32').write_bytes(V.tobytes());(D/f'protected-rollback-{mode}.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
