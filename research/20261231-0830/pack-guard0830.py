from pathlib import Path
import json,hashlib,io,zipfile
W=Path('work0830');O=W/'results';R=Path('work0330/repo/research/20261231-0830');G=O/'guard-final';H=lambda b:hashlib.sha256(b).hexdigest()
files=[p for p in G.glob('*.json')]+[p for p in G.glob('*.f32')]+[p for p in G.glob('swept-*/receipt.json')]
files += [O/'guard-mid'/'receipt.json',O/'guard-mid-lock'/'receipt.json',O/'guard-mid-resume'/'receipt.json',O/'guard-mid-resume'/'candidate.f32']
files += [O/'lift'/f'contacts-{tag}'/'receipt.json' for tag in ('interimStrict','currentStrict','sweepfixStrict','lateStrict')]
files += [G/'sweepfix-final-tag.txt',G/'latefix-final-tag.txt']
files=[p for p in files if p.exists()]
files=sorted(set(files));z=io.BytesIO();items=[]
with zipfile.ZipFile(z,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as zz:
 for p in files:
  b=p.read_bytes();name=p.relative_to(W).as_posix();i=zipfile.ZipInfo(name,date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(i,b);items.append({'file':name,'bytes':len(b),'sha256':H(b)})
b=z.getvalue();parts=[]
for i in range(0,len(b),240000):
 s=b[i:i+240000];n=f'guard0830.part{i//240000:02d}';(R/n).write_bytes(s);parts.append({'file':n,'bytes':len(s),'sha256':H(s)})
(R/'guard0830.json').write_text(json.dumps({'sha256':H(b),'bytes':len(b),'parts':parts,'files':items},indent=2));print('guard',len(items),len(b),H(b),len(parts))
