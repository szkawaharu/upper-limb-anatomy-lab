"""Exact shared mid/post deltoid native buffers, reuse 05:00 same-body payload."""
from pathlib import Path
import json,hashlib,zipfile,io,gzip,shutil
D=Path('work0600');O=D/'results';P=D/'coupled-render-payload';T=D/'coupled-stage/research/20261231-0600';old=Path('work0500/render-payload');R=Path('/tmp/stock-trap-high0330/reference');H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(old/'moving-manifest0500.json'));rows=[];new=[]
for r in m['rows']:
 if 'moving'in r['modes']:rows.append({**r,'modes':['moving','coupled']})
for k in ('v60DeltMid','v60DeltPost'):
 b=(R/f'{k}-faces.bin').read_bytes();fn=f'{k}-coupled-faces0600.u32';(P/fn).write_bytes(b);new.append(P/fn)
 for a in (30,135,171):
  p=O/f'{k}-deltcoupled4-det-{a}.f32';v=p.read_bytes();name=f'{k}-{a}-coupled0600.f32';(P/name).write_bytes(v);new.append(P/name);rows.append({'kind':k,'angle':a,'modes':['coupled'],'file':name,'facesFile':fn,'positionSHA':H(v),'facesSHA':H(b),'vertices':len(v)//12,'faces':len(b)//12})
r=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));m['rig']['171']=next(x['bones']for x in r['stockFrames']if x['angle']==171 and x['yaw']==315);m['rows']=rows;m['scope']=__doc__;m['tag']='deltcoupled4-det';out=P/'coupled-manifest0600.json';out.write_text(json.dumps(m,indent=2));new.append(out)
for r in rows:
 for name in (r['file'],r['facesFile']):
  if not (P/name).exists():shutil.copyfile(old/name,P/name)
z0=io.BytesIO();items=[]
with zipfile.ZipFile(z0,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(new):
  b=p.read_bytes();i=zipfile.ZipInfo(p.name,date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;z.writestr(i,b);items.append(dict(file=p.name,bytes=len(b),sha256=H(b)))
b=z0.getvalue();parts=[]
for i in range(0,len(b),240000):
 s=b[i:i+240000];n=f'coupled-payload0600.part{i//240000:02d}';(T/n).write_bytes(s);parts.append(dict(file=n,bytes=len(s),sha256=H(s)))
(T/'coupled-payload0600.json').write_text(json.dumps(dict(zipSHA=H(b),bytes=len(b),parts=parts,files=items),indent=2));print('pack',len(rows),len(new),len(b),H(b))
