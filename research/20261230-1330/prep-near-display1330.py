"""Apply only the independently stored near-neighbor repair to the exact
0.25-degree buffer, retaining neutral and common source faces."""
from pathlib import Path
import numpy as np,json,hashlib,io,runpy
R=Path('research/20261230-1330');P=Path('/tmp/registry-display1330');H=lambda b:hashlib.sha256(b).hexdigest()
runpy.run_path(str(R/'prep-registry-display1330.py'),run_name='__main__')
r=json.load(open(R/'near-display-recovery1330.json'));b=(R/'near-display-recovery1330.npz').read_bytes();assert H(b)==r['archiveSHA']and len(b)==r['bytes'];q=np.load(io.BytesIO(b));m=json.load(open(P/'manifest.json'))
for row in r['rows']:
 mode=row['mode'];w=next(w for w in m['rows']if w['angle']==.25 and w['mode']==mode);p=P/w['v'];x=np.fromfile(p,'<u4').reshape(-1,3);assert H(x.tobytes())==row['priorSHA']==w['vSHA'];x[q[mode+'_index']]^=q[mode+'_xor'];assert H(x.tobytes())==row['candidateSHA'];x.tofile(p);w['vSHA']=row['candidateSHA']
(P/'manifest.json').write_text(json.dumps(m,indent=2));print('exact near repair on two runtime buffers')
