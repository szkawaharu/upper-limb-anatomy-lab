"""Replay actual verified neutral candidate buffers on the original
same-body renderer. Source facets are original chords, not full conforming
surface yet. Both research modes remain unqualified."""
from pathlib import Path
import numpy as np,json,hashlib,zipfile,io
from scipy.spatial.transform import Rotation
R=Path('research/20261230-1200');P=Path('/tmp/native-lat-field0200');O=Path('/tmp/common-display1200');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));meta=json.load(open(R/'common-map-recovery1200.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32');F=rd('faces').astype('<u4');assert H(X.tobytes())==meta['sourceSHA'];parts=[]
for r in meta['parts']:
 b=(R/r['file']).read_bytes();assert H(b)==r['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==meta['archiveSHA'];arc=zipfile.ZipFile(io.BytesIO(b));assert arc.testzip()is None
r=json.load(open('research/20261230-1100/low-rig-receipt1100.json'));assert r['complete'];rig=next(x['bones']for x in r['rows']if x['requested']==0);rows=[]
S=.00555;pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');source=X.astype(float)/S
for r in meta['rows']:
 b=arc.read(r['file']);assert H(b)==r['sha256'];q=np.load(io.BytesIO(b));assert H(q['mapped'].tobytes())==r['mappedSHA'];p=X.view('<u4').copy();p[q['index']]^=q['xor'];v=p.view('<f4');assert H(v.tobytes())==r['positionSHA'];mode='common-'+r['mode']
 sel=owners!=1 if r['mode']=='slide'else np.ones(len(pins),bool);q0=source[pins[sel]].copy()
 for ow,k in [(1,'scapula'),(2,'humerus')]:
  s=owners[sel]==ow;t=rig[k];q0[s]=Rotation.from_quat(t['q']).apply(q0[s]-np.asarray(t['rest'])/S)+np.asarray(t['p'])/S
 assert np.array_equal(v[pins[sel]],(q0*S).astype('<f4'))
 name=f'0-{mode}-lat.f32';fn=f'{mode}-lat.u32';(O/name).write_bytes(v.tobytes());(O/fn).write_bytes(F.tobytes());rows.append({'angle':0,'mode':mode,'kind':'lat','v':name,'f':fn,'vSHA':H(v.tobytes()),'fSHA':H(F.tobytes()),'vertices':len(v),'faces':len(F)})
(O/'manifest.json').write_text(json.dumps({'scope':__doc__,'poses':{'0':{'angle':0,'bones':rig}},'modes':[r['mode']for r in rows],'rows':rows,'releaseReady':False},indent=2));print('verified',len(rows),'exact payloads')
