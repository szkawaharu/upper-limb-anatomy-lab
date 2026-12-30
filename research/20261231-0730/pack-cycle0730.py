"""Save exact audit/replay receipts and source patch witnesses. Large
reproducible meshes and CI ZIPs are deliberately not retained. Restore by
verified source, rig and script receipts."""
from pathlib import Path
import hashlib,json,zipfile,io,shutil,sys
W=Path('work0730');T=Path('work0330/repo/research/20261231-0730');T.mkdir(exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
files={}
for p in (W/'results').rglob('*'):
 if p.is_file()and (p.suffix=='.json' or p.name.startswith(('ac-patch-','sc-patch-'))and p.suffix=='.npz'):
  files[str(p.relative_to(W))]=p.read_bytes()
for name in ('coupled','pivot'):
 p=W/(name+'-ci')/'receipt.json'
 if p.exists():files[f'actual/{name}-receipt.json']=p.read_bytes()
 for path in [Path('/tmp/ac-stock0730'if name=='coupled'else '/tmp/ac-pivot-stock0730')/'receipt.json',Path('/tmp/ac-stock0730'if name=='coupled'else '/tmp/ac-pivot-stock0730')/'reference'/'receipt.json']:
  if path.exists():files[f'actual/{name}-'+('source'if 'reference' in str(path) else 'replay')+'-receipt.json']=path.read_bytes()
for p in W.glob('*.log'):
 if p.name=='local-render.log':continue
 files[f'logs/{p.name}']=p.read_bytes()
# deterministic ZIP, each file hashed. Source patch binary witnesses small.
buf=io.BytesIO()
with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p,b in sorted(files.items()):
  info=zipfile.ZipInfo(p,date_time=(2026,12,31,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,b)
raw=buf.getvalue();parts=[]
for p in T.glob('cycle0730.part*'):p.unlink()
for i in range(0,len(raw),180000):
 b=raw[i:i+180000];p=T/f'cycle0730.part{i//180000:02d}';p.write_bytes(b);parts.append({'name':p.name,'bytes':len(b),'sha256':H(b)})
m={'scope':__doc__,'zipSHA256':H(raw),'zipBytes':len(raw),'parts':parts,'files':[{'path':p,'bytes':len(b),'sha256':H(b)}for p,b in sorted(files.items())]};(T/'cycle0730.json').write_text(json.dumps(m,indent=2))
with zipfile.ZipFile(io.BytesIO(raw))as z:
 assert len(z.namelist())==len(files)
 for p,b in files.items():assert H(z.read(p))==H(b)
print('archive',len(files),'files',len(raw),'bytes',len(parts),'parts',H(raw))
