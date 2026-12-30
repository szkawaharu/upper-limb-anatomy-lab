"""Replay exact phase-selected raw and compact Float32 buffers on the
same original neutral human body. No public deployment or acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,zipfile,io
from scipy.spatial.transform import Rotation
R0=Path('research/20261230-1200');R=Path('research/20261230-1230');P=Path('/tmp/native-lat-field0200');O=Path('/tmp/phase-display1230');O.mkdir(exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(P/'manifest.json'));meta=json.load(open(R0/'phase-map-recovery1200.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32');F=rd('faces').astype('<u4');assert H(X.tobytes())==meta['sourceSHA']
def parts(root,meta):
 a=[]
 for r in meta['parts']:
  b=(root/r['file']).read_bytes();assert H(b)==r['sha256'];a.append(b)
 b=b''.join(a);assert H(b)==meta['archiveSHA'];return b
arc=zipfile.ZipFile(io.BytesIO(parts(R0,meta)));assert arc.testzip()is None
r=json.load(open(R0/'../20261230-1100/low-rig-receipt1100.json'));assert r['complete'];rig=next(x['bones']for x in r['rows']if x['requested']==0);rows=[];original={}
S=.00555;pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');source=X.astype(float)/S
def write(mode,V,faces):
 name=f'0-{mode}-lat.f32';fn=f'{mode}-lat.u32';(O/name).write_bytes(V.tobytes());(O/fn).write_bytes(faces.tobytes());rows.append({'angle':0,'mode':mode,'kind':'lat','v':name,'f':fn,'vSHA':H(V.tobytes()),'fSHA':H(faces.tobytes()),'vertices':len(V),'faces':len(faces)})
for r in meta['rows']:
 b=arc.read(r['file']);assert H(b)==r['sha256'];q=np.load(io.BytesIO(b));assert H(q['mapped'].tobytes())==r['mappedSHA'];p=X.view('<u4').copy();p[q['index']]^=q['xor'];v=p.view('<f4');assert H(v.tobytes())==r['positionSHA'];mode=r['mode'];original[mode]=v
 sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);q0=source[pins[sel]].copy()
 for ow,k in [(1,'scapula'),(2,'humerus')]:
  s=owners[sel]==ow;t=rig[k];q0[s]=Rotation.from_quat(t['q']).apply(q0[s]-np.asarray(t['rest'])/S)+np.asarray(t['p'])/S
 assert np.array_equal(v[pins[sel]],(q0*S).astype('<f4'));write('phase-raw-'+mode,v,F)
m=json.load(open(R/'phase-compact-display-recovery1230.json'));q=np.load(io.BytesIO(parts(R,m)));Fc=np.cumsum(q['faceDelta'],dtype=np.int64).astype('<u4').reshape(-1,3);assert H(Fc.tobytes())==m['facesSHA'];a=q['append'];s=a.view('<u4').copy();s[q['index']]^=q['xor'];s=s.view('<f4')
for mode,v in [('fixed',a),('slide',s)]:
 orig=original[mode];bits=orig.view('<u4').copy();bits[q[mode+'OrigIndex']]^=q[mode+'OrigXor'];V=np.r_[bits.view('<f4'),v];assert H(V.tobytes())==m[mode+'SHA'];write('phase-compact-'+mode,V,Fc)
(O/'manifest.json').write_text(json.dumps({'scope':__doc__,'poses':{'0':{'angle':0,'bones':rig}},'modes':[x['mode']for x in rows],'rows':rows,'releaseReady':False},indent=2));print('exact payloads',len(rows),flush=True)
