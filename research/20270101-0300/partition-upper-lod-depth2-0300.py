"""Exact dyadic partition of immutable recovered refined upper-trapezius
source millimeter coordinates into common tetra chart. Every original
source vertex and parent face retained; no rounding-tolerance waiver."""
from pathlib import Path
import numpy as np,json,hashlib,sys
P=Path('../grid0300/upper-lod-depth2-canonical0300');r=json.load(open(P/'trap-compare-manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest();m={'files':{}}
for k,f,dtype,shape,sha in [('sourceFloat32','trap-rest-mm.f64','<f8',[r['vertices'],3],r['sourceRestSHA']),('faces','trap-faces.u32','<u4',[r['faces'],3],r['facesSHA'])]:
 b=(P/f).read_bytes();assert H(b)==sha;m['files'][k]={'file':f,'sha256':sha,'dtype':dtype,'shape':shape}
if not(len(sys.argv)>4 and sys.argv[3]=='worker'):(P/'trap-partition-manifest.json').write_text(json.dumps(m))
else:assert json.load(open(P/'trap-partition-manifest.json'))==m
s=Path('research/20261231-1200/partition-common-parallel1200.py').read_text().replace("P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'))","P=Path('../grid0300/upper-lod-depth2-canonical0300');M=json.load(open(P/'trap-partition-manifest.json'))").replace("../grid1200/partition-h","../grid0300/upper-lod-depth2-partition-h").replace("X64=X.astype(float)/float(S)","X64=X.astype(float)")
s=s.replace("src=Path('research/20261231-1000/partition16-1000.py').read_text()","src=Path('research/20261231-1000/partition16-1000.py').read_text().replace(\"P=Path('/tmp/native-lat-field0200')\",\"P=Path('../grid0300/upper-lod-depth2-canonical0300')\").replace(\"open(P/'manifest.json')\",\"open(P/'trap-partition-manifest.json')\").replace(\"def src(i):return tuple(Q.from_float(float(x))/S for x in X[i])\",\"def src(i):return tuple(Q.from_float(float(x)) for x in X[i])\").replace(\"X64=X.astype(float)/float(S)\",\"X64=X.astype(float)\")")
s=s.replace("new=np.array([[float(Q(x)*S)for x in q]for q in coords],'<f4');stem='common-source-partition1200'","new=np.array([[float(Q(x))for x in q]for q in coords],'<f8');stem='trap-source-partition1400'")
assert 'trap-partition-manifest' in s and 'float(Q(x))' in s
exec(compile(s,'exact-trap-source-partition','exec'))
