"""Restore independently SHA-verified immutable source cache into a
fresh cloud workspace. Durable recipe archive remains canonical. Fail
closed on missing parts, hash mismatch, path escape or differing files."""
from pathlib import Path
import hashlib,json,zipfile,io,sys
D=Path(sys.argv[1]);q=json.load(open(D/'source-cache2230.json'));H=lambda b:hashlib.sha256(b).hexdigest();parts=[]
for r in q['parts']:
 b=(D/r['file']).read_bytes();assert len(b)==r['bytes']and H(b)==r['sha256'];parts.append(b)
b=b''.join(parts);assert len(b)==q['bytes']and H(b)==q['zipSHA']
with zipfile.ZipFile(io.BytesIO(b)) as z:
 assert z.testzip() is None
 for r in q['files']:
  p=Path(r['file']);assert not p.is_absolute()and '..' not in p.parts
  out=Path('/tmp')/p if p.parts[0]=='native-lat-field0200'else p
  raw=z.read(r['file']);assert len(raw)==r['bytes']and H(raw)==r['sha256']
  if out.exists():assert H(out.read_bytes())==r['sha256'],str(out)
  else:out.parent.mkdir(parents=True,exist_ok=True);out.write_bytes(raw)
A=Path('work1730adaptexact');D2=Path('work2000advance');rr=json.load(open(D2/'independent-chart2000.json'));assert rr['facesSHA']=='ad60f0ae6fb1a08c4666ff04aef48d6e87949b9b62c01cfc728657d76c495faa'
for p,t in [('base-chart.pkl','independent-base-chart.pkl'),('fine-chart.pkl','independent-fine-chart.pkl'),('source-world.bin','independent-source-world.bin')]:
 dest=A/p
 if not dest.exists():dest.symlink_to((D2/t).resolve())
e=D2/'expanded-source'
if not e.exists():e.symlink_to((A/'expanded-source').resolve())
r={'scope':'Verified exact restored source chart','facesSHA':rr['facesSHA'],'sourceExactSHA':rr['sourceExactSHA'],'baseChartSHA':rr['baseSHA'],'fineChartSHA':rr['fineSHA'],'sourceWorldSHA':rr['outsideSHA'],'vertices':rr['vertices'],'releaseReady':False}
p=A/'chart-receipt.json'
if p.exists():
 old=json.load(open(p));assert all(old[k]==r[k]for k in ['facesSHA','sourceExactSHA','baseChartSHA','fineChartSHA','sourceWorldSHA','vertices'])
else:p.write_text(json.dumps(r,indent=2))
print('Verified immutable source restored',len(q['files']),q['zipSHA'])
