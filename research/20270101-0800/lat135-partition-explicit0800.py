"""Deterministic original per-component source partition aligned to its
candidate chart. Use unchanged rational Freudenthal cutting kernel;
preserve global original vertex/parent IDs. No clinical/display claim."""
from pathlib import Path
import sys,json,hashlib,numpy as np,os,subprocess
H=lambda b:hashlib.sha256(b).hexdigest();c=int(sys.argv[1]);field=Path(sys.argv[2]);z=np.load(field);q=json.load(open(field.with_suffix('.json')));groups=q.get('sourceGroups',[c]);assert c in groups and q['group']==c and sorted(set(groups))==groups;key='-'.join(map(str,groups))
P0=Path('/tmp/native-lat-field0200');m=json.load(open(P0/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P0/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32');F=rd('faces');labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels'];grp=np.where(labels==9,0,labels);I=np.flatnonzero(np.isin(grp,groups));J=np.flatnonzero(np.isin(grp[F[:,0]],groups));assert np.array_equal(I,z['sourceIndices']);assert np.all(np.isin(grp[F[J]],groups))
V=X[I];A=np.searchsorted(I,F[J]).astype('<u4');assert np.array_equal(I[A],F[J])
D=Path('../grid0700')/('component-source-g'+key+'-h'+str(float(z['step']))+'-'+H(z['lo'].tobytes())[:12]);D.mkdir(exist_ok=True);P=D/'original';P.mkdir(exist_ok=True)
# Reuse immutable partition only after independently checking every source/parent identity.
lock=D/'partition0730.lock';import time,atexit
for k in range(1200):
 try:lock.mkdir();break
 except FileExistsError:time.sleep(1)
else:raise RuntimeError('source partition lock not released')
atexit.register(lock.rmdir)
proof=D/'component-source-partition16-1000.json'
if proof.exists():
 r=json.load(open(proof));a=np.load(D/'component-source-partition16-1000.npz');ids=np.load(P/'global-ids.npz');assert np.array_equal(ids['globalVertices'],I) and np.array_equal(ids['globalParents'],J) and np.array_equal(a['source'][:len(V)],V) and np.array_equal(a['origin'],z['lo']) and float(a['step'])==float(z['step']);assert H(a['faces'].tobytes())==r['facesSHA'] and H(a['parent'].tobytes())==r['parentsSHA'] and H(a['tet'].tobytes())==r['tetSHA'];assert H((D/'component-source-partition16-1000-exact.json.gz').read_bytes())==r['exactCoordinatesGzipSHA'];assert r['globalVertexSHA']==H(I.tobytes()) and r['globalParentSHA']==H(J.tobytes());print('VERIFIED PARTITION REUSE',D,flush=True);sys.exit(0)
manifest=dict(scope=__doc__,group=c,sourceGroups=groups,files={})
for n,q in [('sourceFloat32',V.astype('<f4')),('faces',A)]:
 b=q.tobytes();(P/(n+'.bin')).write_bytes(b);manifest['files'][n]=dict(file=n+'.bin',dtype=q.dtype.str,shape=list(q.shape),sha256=H(b))
np.savez_compressed(P/'global-ids.npz',globalVertices=I,globalParents=J);manifest['globalVertexSHA']=H(I.tobytes());manifest['globalParentSHA']=H(J.tobytes());(P/'manifest.json').write_text(json.dumps(manifest,indent=2))
np.savez_compressed(D/'grid.npz',mapped=z['field'],origin=z['lo'],step=z['step'],sourceShape=z['n'])
src=Path('research/20261231-1000/partition16-1000.py').read_text().replace("D=Path('../grid1000/partition16')","D=target").replace("P=Path('/tmp/native-lat-field0200')","P=srcpack")
if os.environ.get('QA_PARTITION_WORKERS'):
 q=json.load(open(field.with_suffix('.json')));phase='000'  # exact field lattice supplied explicitly
 subprocess.run([sys.executable,'research/20270101-0800/lat135-parallel-explicit-grid0800.py',str(float(z['step'])),phase,os.environ['QA_PARTITION_WORKERS']],env={**os.environ,'LAT_COMPONENT_PACK':str(P),'LAT_COMPONENT_TARGET':str(D)},check=True)
 a0=np.load(D/'global.npz');assert np.array_equal(a0['origin'],z['lo'])and np.array_equal(a0['sourceShape'],z['n'])
else:
 sys.argv=[sys.argv[0],'grid.npz'];exec(compile(src,'exact-original-component-source-partition','exec'),{'target':D,'srcpack':P})
# independent global source provenance, incidence2 and exact partition identity.
r=json.load(open(D/'component-source-partition16-1000.json'));a=np.load(D/'component-source-partition16-1000.npz');f=a['faces'];pa=a['parent'];E=np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2)
assert H(f.tobytes())==r['facesSHA'] and H(pa.tobytes())==r['parentsSHA'] and np.array_equal(a['source'][:len(V)],V)
r.update(dict(group=c,sourceGroups=groups,globalVertexSHA=H(I.tobytes()),globalParentSHA=H(J.tobytes()),globalSourceFacesSHA=H(F.tobytes()),closedEdgeIncidence2=True,globalSourceParents=len(J),releaseReady=False));(D/'component-source-partition16-1000.json').write_text(json.dumps(r,indent=2));print('PARTITION_PATH',D,'children',len(f),'source parents',len(J))
