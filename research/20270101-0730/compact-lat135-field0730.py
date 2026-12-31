"""Store only binary64 field, lattice/occupancy and reference arrays, not
duplicated original vertex index/position data. Restore exact deterministic
full NPZ and verify original file/field/position/owner source identity.
Chunk compact files for bounded Git transfer; not a release."""
from pathlib import Path
import numpy as np,json,hashlib,sys,io,importlib.util
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0700');R=Path(__file__).resolve().parent
p=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(p);p.loader.exec_module(g)
cmd,tag=sys.argv[1:];full=G/(tag+'.npz');meta=R/(tag+'-recover0730.json')
if cmd=='pack':
 z=np.load(full);q=json.load(open(full.with_suffix('.json')));assert H(full.read_bytes())==q['fileSHA'] and H(z['field'].tobytes())==q['fieldSHA']and H(z['position'].tobytes())==q['positionSHA']
 keys=[k for k in z.files if k not in ['sourceIndices','position']];b=io.BytesIO();np.savez_compressed(b,**{k:z[k]for k in keys});a=b.getvalue();parts=[]
 for j in range(0,len(a),150000):
  v=a[j:j+150000];p=R/(tag+f'-recover0730.part{j//150000:02d}');p.write_bytes(v);parts.append(dict(name=p.name,bytes=len(v),sha256=H(v)))
 m=dict(scope=__doc__,tag=tag,group=q['group'],mode=q['mode'],sourceGroups=q.get('sourceGroups'),fullFileSHA=q['fileSHA'],fieldSHA=q['fieldSHA'],positionSHA=q['positionSHA'],sourceIndicesSHA=H(z['sourceIndices'].tobytes()),keys=z.files,compactSHA=H(a),compactBytes=len(a),parts=parts,releaseReady=False);meta.write_text(json.dumps(m,indent=2));print('pack',tag,len(a),'full',full.stat().st_size)
elif cmd!='restore':raise SystemExit('pack or restore')
m=json.load(open(meta));a=b''.join((R/p['name']).read_bytes()for p in m['parts']);assert H(a)==m['compactSHA']and len(a)==m['compactBytes']
for p in m['parts']:assert H((R/p['name']).read_bytes())==p['sha256']
z=np.load(io.BytesIO(a));c=m['group'];groups=m.get('sourceGroups');I=np.flatnonzero(np.isin(g.grp,groups))if groups else np.flatnonzero(g.grp==c);assert H(I.tobytes())==m['sourceIndicesSHA'];j,w=g.weights(g.X[I],z['lo'],z['n'],float(z['step']));pos=(np.einsum('ij,ijk->ik',w,z['field'][j])*g.S).astype('<f4')
assert H(pos.tobytes())==m['positionSHA'] and H(z['field'].tobytes())==m['fieldSHA']
q=dict(z);q.update(sourceIndices=I,position=pos);b=io.BytesIO();np.savez_compressed(b,**{k:q[k]for k in m['keys']});raw=b.getvalue();assert H(raw)==m['fullFileSHA']
if cmd=='restore':full.write_bytes(raw)
else:assert full.read_bytes()==raw
print('verified exact full file',tag,len(raw),H(raw))
