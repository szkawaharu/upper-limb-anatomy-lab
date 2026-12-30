"""Decode actual sampled buffers. Sequential predictors compress bytes
only; no interpolation acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,io,runpy
R=Path('research/20261230-1430');P=Path('/tmp/registry-display1330');H=lambda b:hashlib.sha256(b).hexdigest()
runpy.run_path(str(R/'prep-first-dense-display1430.py'),run_name='__main__')
r=json.load(open(R/'dense-sequence-recovery1430.json'));parts=[]
for q in r['parts']:
 b=(R/q['file']).read_bytes();assert H(b)==q['sha256']and len(b)==q['bytes'];parts.append(b)
b=b''.join(parts);assert H(b)==r['archiveSHA'];q=np.load(io.BytesIO(b));m=json.load(open(P/'manifest.json'));rig=json.load(open('research/20261230-1300/first-dense-rig-bones1300.json'))
for mode in ['fixed','slide']:
 p0=np.fromfile(P/f'0-{mode}-lat.f32','<f4');p1=np.fromfile(P/f'0.03125-{mode}-lat.f32','<f4');t=next(x for x in m['rows']if x['mode']==mode and x['angle']==0)
 for row in [x for x in r['rows']if x['mode']==mode]:
  assert H(p0.tobytes())==row['prevprevSHA']and H(p1.tobytes())==row['prevSHA'];pred=(2*p1.astype(float)-p0.astype(float)).astype('<f4');assert H(pred.tobytes())==row['predictorSHA'];delta=np.ascontiguousarray(q[row['key']+'_plane'].T).view('<u4').reshape(-1);u=pred.view('<u4')+delta;v=u.view('<f4');assert H(v.tobytes())==row['candidateSHA'];a=row['angle'];fn=f'{a:g}-{mode}-lat.f32';v.tofile(P/fn);m['rows'].append({**t,'angle':a,'v':fn,'vSHA':row['candidateSHA']});m['poses'][str(a)]={'angle':a,'bones':rig[str(a)]};p0,p1=p1,v
 # prep-first retains original endpoint file even though its row was filtered.
 e=json.load(open(Path('research/20261230-1330/near-display-recovery1330.json')));sha=next(x['candidateSHA']for x in e['rows']if x['mode']==mode);fn=f'0.25-{mode}-lat.f32';assert H((P/fn).read_bytes())==sha;m['rows'].append({**t,'angle':.25,'v':fn,'vSHA':sha})
m['poses']['0.25']={'angle':.25,'bones':rig['0.25']};assert len(m['rows'])==18 and len(m['poses'])==9
(P/'manifest.json').write_text(json.dumps(m,indent=2));print('exact 18 sampled payloads')
