"""Replay exact contact-protected and ULP-rounded candidate buffers,
unaltered original 17-muscle body and original neutral rig."""
from pathlib import Path
import numpy as np,json,hashlib,io,runpy
R=Path('research/20261230-1230');O=Path('/tmp/protected-display1230');O.mkdir(exist_ok=True);P=Path('/tmp/phase-display1230');H=lambda b:hashlib.sha256(b).hexdigest()
runpy.run_path(str(R/'prep-phase-display1230.py'),run_name='__main__')
m=json.load(open(R/'protected-display-recovery1230.json'));parts=[]
for p in m['parts']:
 b=(R/p['file']).read_bytes();assert H(b)==p['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==m['archiveSHA'];q=np.load(io.BytesIO(b));old=json.load(open(P/'manifest.json'));rows=[];values={}
for mode in ['fixed','slide']:
 v=np.fromfile(P/f'0-phase-compact-{mode}-lat.f32','<f4').reshape(-1,3);F=np.fromfile(P/f'phase-compact-{mode}-lat.u32','<u4').reshape(-1,3);assert H(F.tobytes())==m['facesSHA'];values[mode]=v
 for r in [x for x in m['rows']if x['mode']==mode]:
  a=values[mode];assert H(a.tobytes())==r['referenceSHA'];V=a.view('<u4').copy();V[q[r['key']+'_index']]^=q[r['key']+'_xor'];V=V.view('<f4');assert H(V.tobytes())==r['positionSHA'];values[mode]=V;name=r['label']+'-'+mode;fn=f'0-{name}-lat.f32';ff=f'{name}-lat.u32';(O/fn).write_bytes(V.tobytes());(O/ff).write_bytes(F.tobytes());rows.append({'angle':0,'mode':name,'kind':'lat','v':fn,'f':ff,'vSHA':H(V.tobytes()),'fSHA':H(F.tobytes()),'vertices':len(V),'faces':len(F)})
(O/'manifest.json').write_text(json.dumps({'scope':__doc__,'poses':old['poses'],'modes':[r['mode']for r in rows],'rows':rows,'releaseReady':False},indent=2));print('verified',len(rows),'exact payloads')
