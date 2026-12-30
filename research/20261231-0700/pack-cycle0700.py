"""Compact exact recovery for the 07:00 cycle. All numerical JSON audits,
selected changed F32 recovery buffers and source scripts; no raw atlas,
time-limited raw CI ZIP or duplicate Library storage."""
from pathlib import Path
import hashlib,json,gzip,zipfile,io
D=Path('work0700');O=D/'results';T=Path('work0330/repo/research/20261231-0700');H=lambda b:hashlib.sha256(b).hexdigest()
def parts(name,b,files=None):
 rows=[]
 for i in range(0,len(b),240000):
  j=i//240000;p=T/f'{name}.part{j:02d}';x=b[i:i+240000];p.write_bytes(x);rows.append({'file':p.name,'bytes':len(x),'sha256':H(x)})
 out={'bytes':len(b),'sha256':H(b),'parts':rows}
 if files is not None:out['files']=files
 (T/f'{name}.json').write_text(json.dumps(out,indent=2));print(name,len(b),len(rows),H(b));return out
aud={}
for p in sorted(O.rglob('*.json')):
 if p.name.startswith('actual-'):continue
 aud[str(p.relative_to(D))]=json.loads(p.read_text())
b=gzip.compress(json.dumps(aud,separators=(',',':')).encode(),mtime=0);parts('cycle-audits0700',b,sorted(aud))
patterns=['v60DeltMid-alpha-lp-arap-*-135.f32','v60DeltMid-alpha-dynamic-*-135.f32','v60DeltMid-single-guarded1-135.f32','v60DeltMid-joint-guard2-*.f32','v60DeltMid-joint-guard3-scaled-*.f32','v60DeltMid-chart-rbf-*.f32']
sel=set(p for pat in patterns for p in O.glob(pat));z0=io.BytesIO();items=[]
with zipfile.ZipFile(z0,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(sel):
  b=p.read_bytes();i=zipfile.ZipInfo(str(p.relative_to(D)),date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;z.writestr(i,b);items.append({'file':str(p.relative_to(D)),'bytes':len(b),'sha256':H(b)})
parts('extra-recovery0700',z0.getvalue(),items)
