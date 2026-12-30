"""Pack just new local candidate exact buffers; reuse original 05:00 payload."""
from pathlib import Path
import json,hashlib,zipfile,io,sys,shutil
D=Path('work0530');O=D/'results';P=D/'render-payload';T=D/'stage/research/20261231-0530';old=Path('work0500/render-payload');tag=sys.argv[1];H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(old/'moving-manifest0500.json'));rows=[];new=[]
for r in m['rows']:
 if 'moving'not in r['modes']:continue
 r={**r,'modes':['moving']};k=r['kind'];a=r['angle'];p=O/f'{k}-{tag}-{a}.f32'
 if k=='v59TrapUpper' or H(p.read_bytes())==r['positionSHA']:
  r['modes'].append('local');rows.append(r);continue
 rows.append(r);name=f'{k}-{a}-local0530.f32';b=p.read_bytes();assert len(b)==r['vertices']*12;(P/name).write_bytes(b);new.append(P/name);rows.append({**r,'modes':['local'],'file':name,'positionSHA':H(b)})
m['scope']=__doc__;m['rows']=rows;m['localTag']=tag;out=P/'local-manifest0530.json';out.write_text(json.dumps(m,indent=2));new.append(out)
# local independent validator sees both prior and new fields.
for r in rows:
 for name in (r['file'],r['facesFile']):
  if not (P/name).exists():shutil.copyfile(old/name,P/name)
f=io.BytesIO();items=[]
with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(new):
  b=p.read_bytes();i=zipfile.ZipInfo(p.name,date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;z.writestr(i,b);items.append(dict(file=p.name,bytes=len(b),sha256=H(b)))
b=f.getvalue();parts=[]
for i in range(0,len(b),240000):
 s=b[i:i+240000];n=f'local-payload0530.part{i//240000:02d}';(T/n).write_bytes(s);parts.append(dict(file=n,bytes=len(s),sha256=H(s)))
(T/'local-payload0530.json').write_text(json.dumps(dict(zipSHA=H(b),bytes=len(b),parts=parts,files=items),indent=2));print('pack',tag,len(rows),'new positions',len(new)-1,len(b),H(b))
