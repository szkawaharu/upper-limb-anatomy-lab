"""Generate angle-weighted render payload from exact sparse diagnostic.
Use unchanged mesh/rig; angle-weighted full and sparse normals are supplied
as bytes with independent browser-side recomputation and comparison."""
from pathlib import Path
import hashlib,json,shutil
P=Path('../grid1000/sparse-payload');O=Path('../grid1000/angle-payload');O.mkdir(parents=True,exist_ok=True);R=Path('research/20270101-1000')
q=json.load(open(P/'manifest.json'));assert q==json.load(open(R/'sparse-payload-manifest1000.json'))
n=json.load(open(R/'source-tessellation-normals1000.json'));c=json.load(open(R/'source-coherent-normal1000.json'));H=lambda b:hashlib.sha256(b).hexdigest()
out=dict(q,scope=__doc__,rows=[])
for row in q['rows'][:2]:
 for k in ('hi','lo','f'):
  b=(P/row[k]).read_bytes();assert H(b)==row[{'hi':'highSHA','lo':'lowSHA','f':'facesSHA'}[k]];(O/row[k]).write_bytes(b)
 out['rows'].append(row)
 a=row['mode']+'-angle-normal.bin';b=(P/a).read_bytes();assert H(b)==n['files'][a];(O/a).write_bytes(b)
 out['rows'].append(dict(row,mode=row['mode']+'-angle',normal=a,normalSHA=H(b),angleWeighted=True))
 a=row['mode']+'-coherent-normal.bin';b=(P/a).read_bytes();assert H(b)==c['files'][a];(O/a).write_bytes(b)
 out['rows'].append(dict(row,mode=row['mode']+'-coherent',normal=a,normalSHA=H(b),coherent=True))
(O/'manifest.json').write_text(json.dumps(out,indent=2))
if (R/'angle-payload-manifest1000.json').exists():assert out==json.load(open(R/'angle-payload-manifest1000.json'))
print([(x['mode'],x['faces'])for x in out['rows']])
