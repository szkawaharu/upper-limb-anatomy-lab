"""Compact exact witness ledgers and field coefficients; no atlas duplication.
Restore verifies each chunk and each file against recorded SHA256."""
from pathlib import Path
import sys,hashlib,json,io,zipfile
D=Path('research/20261231-1230');G=Path('../grid1230');C=Path('../grid1200');H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[2] if len(sys.argv)>2 else 'baseline-neighbor'
manifest=D/(tag+'.json')
if sys.argv[1]=='pack':
 files=sorted(G.glob('commonrefine-*-ledger.json.gz')) if tag=='baseline-neighbor' else sorted(G.glob('commonneighbor-*-ledger.json.gz'))
 if tag=='baseline-neighbor':assert len(files)==32
 else:assert len(files)==32;files+=sorted(C.glob('commonneighbor-*.npz'))
 assert files
 b=io.BytesIO();records=[]
 with zipfile.ZipFile(b,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for p in files:
   data=p.read_bytes();name=('grid1200/'if p.parent==C else 'grid1230/')+p.name;z.writestr(name,data);records.append({'name':name,'sha':H(data),'bytes':len(data)})
 raw=b.getvalue();parts=[]
 for i in range(0,len(raw),60000):
  data=raw[i:i+60000];path=D/(tag+f'.part{i//60000:02d}');path.write_bytes(data);parts.append({'name':path.name,'bytes':len(data),'sha':H(data)})
 manifest.write_text(json.dumps({'archiveSHA':H(raw),'files':records,'parts':parts},indent=2))
else:
 q=json.load(open(manifest));parts=[]
 for r in q['parts']:
  b=(D/r['name']).read_bytes();assert len(b)==r['bytes']and H(b)==r['sha'];parts.append(b)
 raw=b''.join(parts);assert H(raw)==q['archiveSHA']
 with zipfile.ZipFile(io.BytesIO(raw))as z:
  for r in q['files']:
   b=z.read(r['name']);assert len(b)==r['bytes']and H(b)==r['sha'];path=Path('..')/r['name'];path.parent.mkdir(exist_ok=True);path.write_bytes(b)
 print('exact recovered',len(q['files']))
