"""Decode exact actual 1/32° pose buffers from the verified reference
endpoints. Predictor used as file compression only."""
from pathlib import Path
import numpy as np,json,hashlib,io,runpy
R=Path('research/20261230-1430');P=Path('/tmp/registry-display1330');H=lambda b:hashlib.sha256(b).hexdigest()
runpy.run_path('research/20261230-1330/prep-near-display1330.py',run_name='__main__')
r=json.load(open(R/'first-dense-display-recovery1430.json'));parts=[]
for row in r['parts']:
 b=(R/row['file']).read_bytes();assert H(b)==row['sha256']and len(b)==row['bytes'];parts.append(b)
b=b''.join(parts);assert H(b)==r['archiveSHA'];q=np.load(io.BytesIO(b));m=json.load(open(P/'manifest.json'));rig=json.load(open('research/20261230-1300/first-dense-rig-bones1300.json'));a=r['angle']
for row in r['rows']:
 mode=row['mode'];x=np.fromfile(P/f'0-{mode}-lat.f32','<f4');y=np.fromfile(P/f'0.25-{mode}-lat.f32','<f4');assert H(x.tobytes())==row['neutralSHA']and H(y.tobytes())==row['endpointSHA'];pred=x.copy()if row['predictor']=='neutral'else (x.astype(float)+(y.astype(float)-x.astype(float))*(a/.25)).astype('<f4');assert H(pred.tobytes())==row['predictorSHA'];u=pred.view('<u4');delta=np.ascontiguousarray(q[mode+'_plane'].T).view('<u4').reshape(-1);u=(u^delta)if row['encoding']=='xor'else(u+delta);assert H(u.tobytes())==row['candidateSHA'];fn=f'{a:g}-{mode}-lat.f32';u.tofile(P/fn);t=next(x for x in m['rows']if x['mode']==mode and x['angle']==0);m['rows'].append({**t,'angle':a,'v':fn,'vSHA':row['candidateSHA']})
m['poses'][str(a)]={'angle':a,'bones':rig[str(a)]};m['rows']=[x for x in m['rows']if x['angle'] in [0,a]];m['poses']={k:v for k,v in m['poses'].items()if float(k)in [0,a]};(P/'manifest.json').write_text(json.dumps(m,indent=2));print('exact first dense sample decoded')
