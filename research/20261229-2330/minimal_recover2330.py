"""Restore pinned native geometry and prior static research cache after a
cloud workspace reset, without downloading the original large screenshot
artifacts or recreating source topology. Requires repo-meta fetched at a
research revision containing research/20261229-2330. No production changes."""
from pathlib import Path
import sys,subprocess,hashlib,json,zlib,base64,numpy as np
r=Path.cwd();ref=sys.argv[1]if len(sys.argv)>1 else 'origin/redesign/v077-muscle';H=lambda b:hashlib.sha256(b).hexdigest()
def git(p):
 return subprocess.check_output(['git','-C',str(r/'repo-meta'),'show',ref+':'+p])
def store(p,b,sha=None):
 if sha:assert H(b)==sha,(p,H(b),sha)
 p=r/p;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b);return p
def unpack(t,name):
 b=git(name);store(Path('recover'+t)/'restored-proof.json',b)
 j=json.loads(b);f=j.get('files',{})
 if isinstance(f,dict):f=[dict(name=k,**v)for k,v in f.items()]
 for v in f:
  p=Path('recover'+t)/v['name']
  if not p.resolve().is_relative_to((r/('recover'+t)).resolve()):continue
  d=zlib.decompress(base64.b64decode(v['data']));store(p,d,v.get('sha',v.get('sha256')))
for t,n in [('1600','lev-source-radial-recovery-proof'),('1730','neighbor-native-source-proof'),('1830','serratus-contact-and-exact-shared-proof'),('1900','geometry-proof'),('2030','geometry-proof'),('2100','geometry-proof')]:
 unpack(t,'research/v077-20261229-'+t+'-'+n+'.json')
unpack('2300','research/20261229-2300/proof2300.json')
source=store(Path('recover1900/recovery1228-1330/lat-sheet-raw-all1330.npz'),git('research/20261229-2330/native-lat-source2330.npz'),'e497ca916dd6dc635b65f0050b39409d13deca011c44956e4269fe9ff1196828')
d=json.loads(git('research/20261229-2330/native-source-supports2330.json'));assert d['sourceArchiveSHA']==H(source.read_bytes());store(Path('recover1900/rig/p90-native.json'),json.dumps(d['rig']).encode());store(Path('recover1600/scripts/atlas/receipt.json'),(r/'recover1600/atlas/receipt.json').read_bytes())
base=store(Path('recover2330/grid5-cluster23-hinge0-combined2330.npz'),git('research/20261229-2330/grid5-cluster23-hinge0-combined2330.npz'),'d764b1343e48dd53baf92e1b1463c252fa3ecc381dd7ba83136ec5ce28ab99ff')
q=np.load(source);p=np.load(base)
for k in (0,7,8,9):
 i=np.flatnonzero(q['labels']==k);x=q['X'][i];mp=np.full(len(q['X']),-1,int);mp[i]=np.arange(len(i));F=mp[q['F'][q['labels'][q['F'][:,0]]==k]];s=d['sheet'][str(k)];assert H(x.tobytes())==s['sourceX']and H(F.tobytes())==s['sourceF']
 np.savez_compressed(r/f'recover2030/lat90-sheet{k}-recovered2030.npz',X=x,F=F,positions=p[f'positions{k}'],fixed=np.array(s['fixed'],int),owners=np.array(s['owners'],int))
v=store(Path('recover1730/serratus-exact-restore-native1730.npz'),git('research/20261229-1730/serratus-exact-restore-native1730.npz'));w=store(Path('recover1830/serratus-contact90-recovery1830.npz'),git('research/20261229-1830/serratus-contact90-recovery1830.npz'))
cache=store(Path('recover2300/source-static-cache2300.zip'),git('research/20261229-2300/source-static-cache2300.zip'),'ca7a6241cdd4429a2a9b13e3fd1a7896a9d5e048137cc261327b6fadc7b4cf0a')
import zipfile
with zipfile.ZipFile(cache)as z:
 for f in z.namelist():
  p=Path('recover2300')/f;assert p.resolve().is_relative_to((r/'recover2300').resolve());store(p,z.read(f))
z=np.load(v);w=np.load(w);x=z['restF32'].astype(float)/.00555;y=w['positionsF32'].astype(float)/.00555;f=z['faces'];m=json.load(open('recover2300/source-cache-0-serratus2300.json'));assert H(x.tobytes())==m['secondSourceVertices']and H(f.tobytes())==m['secondSourceFaces']
np.savez_compressed('recover2030/serratus-exact-display2030.npz',rest=x,pose=y,faces=f)
print('Restored native source',H(source.read_bytes()),'and candidate',H(base.read_bytes()),'with fixed supports and source cache. Bone atlas needs separate restore_atlas.py and pinned Git tree. Actual visual comparison needs original authorized artifacts separately.')
