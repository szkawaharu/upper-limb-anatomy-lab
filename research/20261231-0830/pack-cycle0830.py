from pathlib import Path
import json,hashlib,io,zipfile
W=Path('work0830');O=W/'results';R=Path('work0330/repo/research/20261231-0830');H=lambda b:hashlib.sha256(b).hexdigest()
files=[p for p in O.glob('*.json') if p.name not in ('actual-raw-proof0830.json','actual-raw-normal0830.json','proxy-pin-root0830.json','coarse-pin-witness0830.json')]
files += list(O.glob('*-source-*0830.f64'))
files += list((O/'raw').glob('*.json'))+list((O/'raw').glob('*-parent.bin'))+list((O/'raw').glob('*-sourceFaceIds.bin'))+list((O/'raw').glob('*-rest64.bin'))
files += list((O/'lift').glob('*.json'))+list((O/'lift').glob('contacts-*/receipt.json'))
files += list(O.glob('v60DeltMid-135-*0700.f32'))+[O/'v60DeltMid-faces0700.u32']
# Keep actual used positions in separate raw-render archive; other variants reproducible from immutable source and scripts.
files=sorted(set(files));z=io.BytesIO();items=[]
with zipfile.ZipFile(z,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as zz:
 for p in files:
  b=p.read_bytes();name=p.relative_to(W).as_posix();i=zipfile.ZipInfo(name,date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(i,b);items.append({'file':name,'bytes':len(b),'sha256':H(b)})
b=z.getvalue();parts=[]
for i in range(0,len(b),240000):
 s=b[i:i+240000];n=f'cycle0830.part{i//240000:02d}';(R/n).write_bytes(s);parts.append({'file':n,'bytes':len(s),'sha256':H(s)})
(R/'cycle0830.json').write_text(json.dumps({'sha256':H(b),'bytes':len(b),'parts':parts,'files':items},indent=2));print('cycle',len(items),len(b),H(b),len(parts))
