from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha1,sha256
import json,re,subprocess
src=Path('../preview-direction-motion/anatomy/cervical-data.js')
entries=re.findall(r'file:\s*"((?:FMA|BP)[0-9]+\.stl)",\s*bytes:\s*(\d+),\s*sha:\s*"([a-f0-9]{40})"',src.read_text())
assert len(entries)==28
atlas=Path('e24-recovery-cervical-atlas');atlas.mkdir(exist_ok=True)
remote='https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'
def fetch(x):
 name,count,oid=x;count=int(count);p=atlas/name
 if p.exists():b=p.read_bytes()
 else:
  f=p.with_suffix('.tmp');subprocess.run(['curl','-fsSL','--max-time','90','--retry','2',remote+name,'-o',str(f)],check=True);b=f.read_bytes()
 assert len(b)==count and sha1(f'blob {count}\0'.encode()+b).hexdigest()==oid,(name,count,len(b))
 if not p.exists():f.replace(p)
 print(name,'verified',flush=True)
 return name,sha256(b).hexdigest()
with ThreadPoolExecutor(max_workers=6) as p:ans=dict(p.map(fetch,entries))
(atlas/'manifest.json').write_text(json.dumps(ans,indent=2)+'\n')
