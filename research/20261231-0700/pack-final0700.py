from pathlib import Path
import hashlib,json,zipfile,io
D=Path('work0700');O=D/'results';T=Path('work0330/repo/research/20261231-0700');H=lambda b:hashlib.sha256(b).hexdigest()
sel=[O/'joint-guard4-full-independent0700.json',O/'patch-joint-guard40700.json',O/'joint-guard4-linear-exact-shape0700.json',O/'joint-guard4-locks0700.json',O/'joint-guard4-swept-locks0700.json']
sel+=list(O.glob('v60DeltMid-joint-guard4-*.f32'))+list(O.glob('v60DeltMid-joint-guard4-*-bone-delta0700.json'))+list(O.glob('exact-joint-guard4-*/receipt.json'))+list(O.glob('swept-joint-guard4-*/receipt.json'))
z0=io.BytesIO();items=[]
with zipfile.ZipFile(z0,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(sel):
  b=p.read_bytes();i=zipfile.ZipInfo(str(p.relative_to(D)),date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;z.writestr(i,b);items.append({'file':str(p.relative_to(D)),'bytes':len(b),'sha256':H(b)})
b=z0.getvalue();rows=[]
for i in range(0,len(b),240000):
 j=i//240000;p=T/f'joint-guard4-recovery0700.part{j:02d}';x=b[i:i+240000];p.write_bytes(x);rows.append({'file':p.name,'bytes':len(x),'sha256':H(x)})
(T/'joint-guard4-recovery0700.json').write_text(json.dumps({'bytes':len(b),'sha256':H(b),'parts':rows,'files':items},indent=2));print(len(items),len(b),len(rows),H(b))
with zipfile.ZipFile(io.BytesIO(b))as z:
 assert z.testzip()is None
 for a in items:assert H(z.read(a['file']))==a['sha256']
