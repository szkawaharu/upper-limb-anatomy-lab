"""Prepare exact native source latissimus buffers for original WebKit
neutral comparison. The other 16 visible muscles remain original."""
from pathlib import Path
import json,hashlib,zipfile,io,numpy as np
R=Path('research/20261230-1100');P=Path('/tmp/native-lat-field0200');OUT=Path('/tmp/neutral-display1100');OUT.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));meta=json.load(open(R/'neutral-display-candidates1100.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32');F=rd('faces').astype('<u4');assert H(X.tobytes())==meta['sourceSHA'];U={'source':X.view('<u4')};b=b''.join((R/r['file']).read_bytes()for r in meta['parts']);assert H(b)==meta['archiveSHA'];arc=zipfile.ZipFile(io.BytesIO(b));assert arc.testzip()is None
r=json.load(open(R/'low-rig-receipt1100.json'));assert r['complete'];rig=next(x['bones']for x in r['rows']if x['requested']==0)
pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels'];sr=json.load(open('research/20261229-2330/native-source-supports2330.json'))['coincidentSourceCoordinates'];from scipy.spatial import cKDTree
a=np.flatnonzero(labels==0)[sr['0']];b=np.flatnonzero(labels==9)[sr['9']];d,j=cKDTree(X[b]).query(X[a]);assert np.max(d)==0
from scipy.spatial.transform import Rotation
S=.00555;original=X.astype(float)/S
rows=[]
for q in meta['rows']:
 raw=arc.read(q['file']);assert H(raw)==q['deltaSHA'];z=np.load(io.BytesIO(raw));v=U[q['reference']].copy();v[z['index']]^=z['xor'];f=v.view('<f4');assert H(f.tobytes())==q['positionSHA'];assert np.array_equal(f[a],f[b[j]])
 # exact original model owner points under the actual rig. The slide
 # hypothesis alone permits release of 38 ambiguous scapular pins.
 sel=owners!=1 if q['mode'].startswith('slide')else np.ones(len(pins),bool);p=original[pins[sel]].copy()
 for ow,k in [(1,'scapula'),(2,'humerus')]:
  s=owners[sel]==ow;t=rig[k];p[s]=Rotation.from_quat(t['q']).apply(p[s]-np.asarray(t['rest'])/S)+np.asarray(t['p'])/S
 assert np.array_equal(f[pins[sel]],(p*S).astype('<f4'));U[q['mode']]=v;name='0-'+q['mode']+'-lat.f32';(OUT/name).write_bytes(f.tobytes());rows.append({'angle':0,'mode':q['mode'],'kind':'lat','v':name,'f':'lat.u32','vSHA':q['positionSHA'],'fSHA':H(F.tobytes()),'vertices':len(X),'faces':len(F)})
(OUT/'lat.u32').write_bytes(F.tobytes());(OUT/'manifest.json').write_text(json.dumps({'scope':__doc__,'poses':{'0':{'angle':0,'bones':rig}},'modes':[r['mode']for r in rows],'rows':rows,'releaseReady':False},indent=2));print('verified',len(rows),'exact neutral payloads')
