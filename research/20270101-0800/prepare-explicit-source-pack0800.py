"""Prepare the established source-only pack for exact C++ partition
from a specific immutable identity lattice, without starting old slow
Python partition workers. No posed geometry used."""
from pathlib import Path
import numpy as np,json,hashlib,sys
H=lambda b:hashlib.sha256(b).hexdigest();p=Path(sys.argv[1]);q=json.load(open(p.with_suffix('.json')));z=np.load(p);c=q['group'];groups=q.get('sourceGroups',[c]);P0=Path('/tmp/native-lat-field0200');m=json.load(open(P0/'manifest.json'))
def rd(k):
 r=m['files'][k];b=(P0/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X=rd('sourceFloat32');F=rd('faces');labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels'];grp=np.where(labels==9,0,labels);I=np.flatnonzero(np.isin(grp,groups));J=np.flatnonzero(np.isin(grp[F[:,0]],groups));assert np.array_equal(I,z['sourceIndices']);assert np.all(np.isin(grp[F[J]],groups));V=X[I];A=np.searchsorted(I,F[J]).astype('<u4');assert np.array_equal(I[A],F[J])
D=Path('../grid0700')/('component-source-g'+'-'.join(map(str,groups))+'-h'+str(float(z['step']))+'-'+H(z['lo'].tobytes())[:12]);D.mkdir(exist_ok=True);P=D/'original';P.mkdir(exist_ok=True)
r=dict(scope=__doc__,group=c,sourceGroups=groups,files={})
for k,v in [('sourceFloat32',V.astype('<f4')),('faces',A)]:
 b=v.tobytes();(P/(k+'.bin')).write_bytes(b);r['files'][k]=dict(file=k+'.bin',dtype=v.dtype.str,shape=list(v.shape),sha256=H(b))
np.savez_compressed(P/'global-ids.npz',globalVertices=I,globalParents=J);r['globalVertexSHA']=H(I.tobytes());r['globalParentSHA']=H(J.tobytes());(P/'manifest.json').write_text(json.dumps(r,indent=2));np.savez_compressed(D/'grid.npz',mapped=z['field'],origin=z['lo'],step=z['step'],sourceShape=z['n']);print(D,len(I),len(J),flush=True)
