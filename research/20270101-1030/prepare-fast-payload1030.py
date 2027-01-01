"""Exact upper sparse geometry; one fast normal field computed from the sparse mesh and 20 source boundary rows. Full reference for independent comparison only."""
from pathlib import Path
import json,gzip,hashlib,shutil
P=Path('../grid1000/sparse-payload');R=Path('research/20270101-1000');O=Path('../grid1030/fast-payload');O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));assert m==json.load(open(R/'sparse-payload-manifest1000.json'));n=json.load(open(R/'source-fastcoherent-normal1000.json'));c=json.load(open(R/'fastcoherent-cpu1000.json'));assert c['boundaryOverrideCount']==20
r=json.load(gzip.open('research/20270101-0030/stock-midpoint-receipt0030.json.gz'));assert r['allPassed'];rig={str(float(x['angle'])).removesuffix('.0'):x['meta']['bones']for x in r['poses']};assert set(rig)=={'134.5','134.75','135'} and rig['135']==m['rig']['135'] and all(x['clavicle']==rig['135']['clavicle']for x in rig.values())
# Verify numerical gates were met at exactly these sampled rig positions, not continuum.
g=json.load(open('research/20270101-0930/upper-lip-three-anchor-contact0930.json'));assert [x['angle']for x in g['rows']]==[134.5,134.75,135] and all(x['addedPairs']==x['removedPairs']==x['candidateSelf']==x['unresolved']==0 for x in g['rows'])
rows=[]
for row in m['rows'][:2]:
 row=dict(row,validAngles=[134.5,134.75,135]);rows.append(row)
 for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  b=(P/row[k]).read_bytes();assert H(b)==row[h];(O/row[k]).write_bytes(b)
 a=row['mode']+'-independent-normal.bin';b=(P/a).read_bytes();assert H(b)==m['independentNormalSHA'][row['mode']];(O/a).write_bytes(b)
 a=row['mode']+'-fastcoherent-normal.bin';b=(P/a).read_bytes();assert H(b)==n['files'][a];(O/a).write_bytes(b);rows.append(dict(row,mode=row['mode']+'-fast',normal=a,normalSHA=H(b),rebuildFast=row['mode']=='sparse135',linearNormal=True))
boundary={}
for k,f in [('ids','fast-boundary-ids.u32'),('corners','fast-boundary-corners.u32'),('weights','fast-boundary-weights.f64')]:
 b=(P/f).read_bytes();assert H(b)==c['boundarySHA'][k];(O/f).write_bytes(b);boundary[k]=dict(file=f,sha=H(b),bytes=len(b))
out=dict(scope=__doc__,rig=rig,rows=rows,independentNormalSHA=m['independentNormalSHA'],boundary=boundary,boundaryCount=20,releaseReady=False);(O/'manifest.json').write_text(json.dumps(out,indent=2));expected=Path('research/20270101-1030/fast-payload-manifest1030.json')
if expected.exists():assert json.load(open(expected))==out
print([(x['mode'],x['faces'])for x in rows],boundary)
