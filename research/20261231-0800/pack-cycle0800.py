"""Exact research receipts, source graph factual readings and reproducible
candidate pose data. No raw atlas, CI ZIP, copyrighted figure/PDF, or
duplicate raw mesh buffers. Per-file and whole ZIP SHA verification."""
from pathlib import Path
import hashlib,json,zipfile,io
W=Path('work0800');T=Path('work0330/repo/research/20261231-0800');H=lambda b:hashlib.sha256(b).hexdigest()
files={str(p.relative_to(W)):p.read_bytes()for p in (W/'results').rglob('*.json')}
for name in ['gh','gh-rest','gh-composite']:
 p=W/(name+'-ci')/'receipt.json'
 if p.exists():files[f'actual/{name}-receipt.json']=p.read_bytes()
 for dir in [Path('/tmp/'+name+'-stock0800'),Path('/tmp/gh-rest-actual-replay0800')if name=='gh-rest'else Path('/tmp/nonexistent')]:
  for p in [dir/'receipt.json',dir/'reference'/'receipt.json']:
   if p.exists():files[f'actual/{dir.name}-'+('source'if 'reference' in str(p) else 'replay')+'-receipt.json']=p.read_bytes()
p=W/'pivot-partial'/'receipt.json'
if p.exists():files['actual/prior-ac-pivot-partial-receipt.json']=p.read_bytes()
p=Path('/tmp/gh-rest-canonical0800/receipt.json')
if p.exists():files['actual/canonical-neutral-replay.json']=p.read_bytes()
for p in W.glob('*.log'):
 if p.name not in ['clone.log','primary-ludewig.txt']:
  # Full exact audit results are already in JSON. Keep short diagnostic
  # summaries and tails, do not duplicate large long logs.
  b=p.read_bytes();files[f'logs/{p.name}']=b if len(b)<120000 else b[-120000:]
buf=io.BytesIO()
with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for n,b in sorted(files.items()):
  info=zipfile.ZipInfo(n,date_time=(2026,12,31,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,b)
raw=buf.getvalue();parts=[]
for p in T.glob('cycle0800.part*'):p.unlink()
for i in range(0,len(raw),240000):
 b=raw[i:i+240000];p=T/f'cycle0800.part{i//240000:02d}';p.write_bytes(b);parts.append({'name':p.name,'bytes':len(b),'sha256':H(b)})
m={'scope':__doc__,'zipSHA256':H(raw),'zipBytes':len(raw),'parts':parts,'files':[{'path':n,'bytes':len(b),'sha256':H(b)}for n,b in sorted(files.items())]};(T/'cycle0800.json').write_text(json.dumps(m,indent=2))
with zipfile.ZipFile(io.BytesIO(raw))as z:
 assert len(z.namelist())==len(files)
 for n,b in files.items():assert H(z.read(n))==H(b)
print('archive',len(files),'files',len(raw),'bytes',len(parts),'parts',H(raw))
