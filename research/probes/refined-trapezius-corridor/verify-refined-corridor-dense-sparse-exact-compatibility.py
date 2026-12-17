"""Compatibility only: select exact already-audited poses without moving or blending any vertices."""
from pathlib import Path
from hashlib import sha256
import ast,gzip,json,re
import numpy as np
H=lambda b:sha256(b).hexdigest()
def fixtures(name,renderer):
 f=Path(renderer);s=f.read_text()
 head=re.search(r"assert digest\(f\)=='([0-9a-f]{64})'",s).group(1)
 entries=ast.literal_eval(s.split('items=',1)[1].splitlines()[0])
 parts=sorted(Path('.').glob(name+'-fixture-??.part'));raw=b''.join(x.read_bytes() for x in parts)
 assert H(raw)==head
 data=gzip.decompress(raw);ns=23187*3
 assert len(data)==ns*8*len(entries)
 prev=None;out={}
 for i,(pose,pin,world) in enumerate(entries):
  u=np.frombuffer(data,offset=ns*8*i,count=ns,dtype='<u8')
  n=u.copy() if prev is None else np.bitwise_xor(u,prev)
  prev=n
  assert H(n.tobytes())==pin
  out[tuple(map(int,pose.split(',')))]=(n,pin,world)
 return out,head
dense,hd=fixtures('dense-midstart-shape-touch','render-opposite-dense-midstart-shape-touch.py')
sparse,hs=fixtures('mid-start-shape-touch-23','render-opposite-mid-start-shape-touch-23.py')
p=Path('refined-corridor-grid-polished.npz');assert H(p.read_bytes())=='40f8c11e6fe032867287bef1f86a3eb8bde3ddf444d14cb3a0d7a2b545ed782f'
other=[]
with np.load(p,allow_pickle=False) as a:
 grid={tuple(q):np.asarray(n,dtype='<f8').view('<u8').reshape(-1) for q,n in zip(a['poses'],a['nodes'])}
 do=sorted(dense.keys()&grid.keys());so=sorted(sparse.keys()&grid.keys())
 for name,library,seams in [('dense',dense,do),('sparse',sparse,so)]:
  for k in seams:
   assert np.array_equal(library[k][0],grid[k])
   other.append(dict(fixture=name,pose=k,decodedMaterialSha256=library[k][1]))
s=sorted(dense.keys()&sparse.keys())
assert s==[(13,59)] and do==[(17,61),(20,62)] and so==[(17,62)]
assert all(np.array_equal(dense[k][0],sparse[k][0]) for k in s)
union={**dense,**sparse}; assert len(union)==10
doc=dict(scope='Offline exact compatibility of two already checked replay fixture sets and geometric corridor support at overlaps. Not runtime, visual continuation for the union, or a phone/device claim.',denseFixtureSha256=hd,sparseFixtureSha256=hs,refinedCorridorSha256=H(p.read_bytes()),denseSparseOverlap=[dict(pose=k,decodedMaterialSha256=dense[k][1]) for k in s],refinedOverlaps=other,exactUnionStations=[dict(pose=k,decodedMaterialSha256=union[k][1],auditedWorldSha256=union[k][2]) for k in sorted(union)],releaseEligible=False)
Path('refined-corridor-dense-sparse-exact-compatibility.json').write_text(json.dumps(doc,indent=2)+'\n')
print('distinct known points',sorted(union),'all overlaps match exactly')
