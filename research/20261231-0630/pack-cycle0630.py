"""Compact exact recovery: all current numerical JSON reports, selected raw
buffers not already in actual payloads, and source scripts. No original
atlas, raw CI ZIPs, or duplicate user Library artifacts."""
from pathlib import Path
import hashlib,json,gzip,zipfile,io
D=Path('work0630');T=Path('work0330/repo/research/20261231-0630');H=lambda b:hashlib.sha256(b).hexdigest()
def parts(name,b,files=None):
 rows=[]
 for i in range(0,len(b),240000):
  j=i//240000;p=T/f'{name}.part{j:02d}';x=b[i:i+240000];p.write_bytes(x);rows.append({'file':p.name,'bytes':len(x),'sha256':H(x)})
 out={'bytes':len(b),'sha256':H(b),'parts':rows}
 if files is not None:out['files']=files
 (T/f'{name}.json').write_text(json.dumps(out,indent=2));print(name,len(b),len(rows),H(b));return out
# preserve source data reports and independent exact witnesses, avoid duplicate
# final LP report copies and raw actual provenance separately below.
aud={}
for d in ['results','results2','results3','results4']:
 for p in sorted((D/d).rglob('*.json')):
  if p.name.startswith('actual-'):continue
  if d=='results3'and p.name.startswith('delt-contact-patch3'):continue
  if d=='results4'and p.name.startswith('delt-contour'):continue
  aud[str(p.relative_to(D))]=json.loads(p.read_text())
b=gzip.compress(json.dumps(aud,separators=(',',':')).encode(),mtime=0);parts('cycle-audits0630',b,sorted(aud))
sel=[D/'results/v60DeltMid-patch17-micro-135.f32',D/'results/v60DeltMid-contour-directed-135.f32',D/'results2/v60DeltMid-delt-contact-patch2-direct-0-2-135.f32']
sel+=list((D/'results').glob('v60DeltMid-joint-window-*.f32'))
# Joint-lock1 is already included in actual joint payload at 90/135/171; unchanged other angles exact stock.
# Exact final failed patch2 and transport trials are reproducible; retain only those not duplicated.
z0=io.BytesIO();items=[]
with zipfile.ZipFile(z0,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(sel):
  b=p.read_bytes();i=zipfile.ZipInfo(str(p.relative_to(D)),date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;z.writestr(i,b);items.append({'file':str(p.relative_to(D)),'bytes':len(b),'sha256':H(b)})
parts('extra-recovery0630',z0.getvalue(),items)
