"""4-way stock/LAT-only/serratus-only/both same measured135 rig diagnostic.
Only exact prior rejected source-linked geometry; no clinical/release claim."""
from pathlib import Path
import json,sys,hashlib,shutil
D=Path('research/20270101-0830');L=Path(sys.argv[1]);O=Path(sys.argv[2]);C=Path('../grid0830/serratus135-cpp')
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
st=json.load(open(D/'full-lat135-payload-manifest0830.json'));m=json.load(open(L/'manifest.json'));assert m==st and m['diagnosticOnly'] and m['modes']==['slide']
r=m['rows'][0];assert r['angle']==135
O.mkdir(parents=True,exist_ok=True)
for name,key in [('f','fSHA'),('hi','highSHA'),('lo','lowSHA')]:
 f=L/r[name];assert H(f)==r[key];shutil.copyfile(f,O/f.name)
q=json.load(open(D/'serratus135-source-map-receipt0830.json'));assert q['edgeFailFaces']==q['areaFailFaces']==q['degenerate']==q['proxyHighMismatches']==0
s={'kind':'serratus','angle':135,'vertices':q['cutVertices'],'faces':q['childFaces'],'decodedSHA':q['hashes']['mapped-decoded.bin'],'diagnosticOnly':True,'releaseReady':False}
for old,new,key,sha in [('mapped-hi.bin','serratus-hi.bin','hi','highSHA'),('mapped-lo.bin','serratus-lo.bin','lo','lowSHA'),('cut-faces.bin','serratus.u32','f','fSHA')]:
 f=C/old;assert H(f)==q['hashes'][old];shutil.copyfile(f,O/new);s[key]=new;s[sha]=H(f)
m['serratus']=s;m['scope']=__doc__;m['comparisonStates']=['stock','serratus-only','lat-only','both'];m['releaseReady']=False
(O/'manifest.json').write_text(json.dumps(m,indent=2));print(json.dumps(s,indent=2))
