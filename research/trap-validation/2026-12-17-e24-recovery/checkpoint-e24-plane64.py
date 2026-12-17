"""Store one independent anatomy validation checkpoint, with no personal data."""
from pathlib import Path
from hashlib import sha256
import json,os,re,zipfile
root=Path.cwd()
parts=Path('e23-integer-slider-ci-parts'); work=Path('e24-plane64-candidate')
stage=Path('/workspace/scratch/b4651699ace7'); stage.mkdir(exist_ok=True)
dest=stage/'upper-limb-anatomy-lab-v077-e24-plane64-checkpoint.zip'
rows=sorted(p for p in work.glob('knot-*.npz') if re.fullmatch(r'knot-\d{2}\.npz',p.name))
assert [p.name for p in rows]==[f'knot-{i:02}.npz' for i in range(1,len(rows)+1)]
include=list(map(Path,['e25-plane64-rig-preparation.mjs','e25-plane64-rig-preparation.json','e24-plane64-closed-shape.py','audit-e24-plane64-closed-shape.py','render-e24-plane64-stationary-compare.py','render-e24-plane64-trusted-nearby-touch.py','recover-e24-cervical-fixtures.py']))
include+=sorted(p for p in root.glob('*plane64-adaptive*') if p.is_file())
include=[p.relative_to(root) if p.is_absolute() else p for p in include]
include+=sorted(parts.glob('*.part'))+sorted(parts.glob('*.json'))+sorted(parts.glob('*.py'))
include+= [parts/'e23-integer-slider-pose-arrays.npz']
if (work/'path.npz').exists() and (work/'volume.json').exists():
 include+=[work/'path.npz',work/'volume.json']
else:
 include+=rows
for p in [work/'independent',Path('e24-plane64-stationary-compare'),Path('e24-plane64-trusted-nearby-touch'),Path('e24-plane64-ordinary-baseline')]:
 include+=sorted(p.glob('*.json'))
include=sorted(set(include))
assert all(p.is_file() and p.resolve().is_relative_to(root) for p in include)
tmp=dest.with_suffix('.tmp')
with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=4) as z:
 m=[]
 for p in include:
  b=p.read_bytes();z.writestr(str(p),b);m.append(dict(path=str(p),bytes=len(b),sha256=sha256(b).hexdigest()))
 cage=Path('../../midrange-audit/visual-local/test-results/pilot/reference/cage.npz').read_bytes();assert sha256(cage).hexdigest()=='e42a0db7fb3613d57811af8825e56440053ce185ef61beaf99a3759fabfb8378'
 z.writestr('reference/cage.npz',cage);m.append(dict(path='reference/cage.npz',bytes=len(cage),sha256=sha256(cage).hexdigest()))
 z.writestr('CHECKPOINT_MANIFEST.json',json.dumps(dict(scope='Trapezius development data for one validation condition only; do not deploy.',knots=len(rows),containsCompletedPath=(work/'path.npz').exists(),entries=m),indent=2))
with zipfile.ZipFile(tmp) as z:assert z.testzip() is None and len(z.namelist())==len(include)+2
os.replace(tmp,dest)
print(json.dumps(dict(file=str(dest),size=dest.stat().st_size,sha256=sha256(dest.read_bytes()).hexdigest(),knots=len(rows),completed=(work/'path.npz').exists())))
