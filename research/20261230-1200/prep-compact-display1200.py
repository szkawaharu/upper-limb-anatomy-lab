"""Raw and compact-conforming candidate replay on same original body.
Both are research diagnostics. Compact Float32 slivers are not waived."""
import runpy,hashlib,json,io
from pathlib import Path
import numpy as np
R=Path('research/20261230-1200');P=Path('/tmp/common-display1200');H=lambda b:hashlib.sha256(b).hexdigest()
runpy.run_path(str(R/'prep-common-display1200.py'),run_name='__main__')
m=json.load(open(R/'compact-display-recovery1200.json'));bs=[]
for r in m['parts']:
 b=(R/r['file']).read_bytes();assert H(b)==r['sha256'];bs.append(b)
b=b''.join(bs);assert H(b)==m['archiveSHA'];q=np.load(io.BytesIO(b));F=np.cumsum(q['faceDelta'],dtype=np.int64).astype('<u4').reshape(-1,3);assert H(F.tobytes())==m['facesSHA']
a=q['append'];s=a.view('<u4').copy();s[q['index']]^=q['xor'];s=s.view('<f4');man=json.load(open(P/'manifest.json'))
for mode,v in [('fixed',a),('slide',s)]:
 name='compact-'+mode;orig=np.fromfile(P/f'0-common-{mode}-lat.f32','<f4').reshape(-1,3);assert len(orig)==m['originalVertices'];bits=orig.view('<u4').copy();bits[q[mode+'OrigIndex']]^=q[mode+'OrigXor'];orig=bits.view('<f4');V=np.r_[orig,v];assert H(V.tobytes())==m[mode+'SHA']
 vf=f'0-{name}-lat.f32';ff=f'{name}-lat.u32';(P/vf).write_bytes(V.tobytes());(P/ff).write_bytes(F.tobytes());man['rows'].append({'angle':0,'mode':name,'kind':'lat','v':vf,'f':ff,'vSHA':H(V.tobytes()),'fSHA':H(F.tobytes()),'vertices':len(V),'faces':len(F)});man['modes'].append(name)
man['scope']=__doc__; (P/'manifest.json').write_text(json.dumps(man,indent=2));print('verified',len(man['rows']),'exact payloads')
