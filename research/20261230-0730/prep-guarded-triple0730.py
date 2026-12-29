"""Append exact corrected native upper trapezius 87 degree mesh to the
existing two-body research payload. Verify the prior same-body join hash."""
from pathlib import Path
import numpy as np,json,hashlib
H=lambda b:hashlib.sha256(b).hexdigest()
p=np.load('/tmp/dual-trap0500/native-trap-p90-87-90-exact.npz');r=np.load('/tmp/ramp-lattice0500.npz');d=np.load('research/20261230-0600/guard-final-delta0600.npz');hi=p['nodesWorldFloat32'][0].copy();hi[r['index']]=r['position'][0];v=hi[d['baseIndices']].copy();v.view('<u4')[np.searchsorted(d['baseIndices'],d['index'])]^=d['xor'][0];assert H(v.tobytes())==str(d['frameSHA'][0]);hi[d['baseIndices']]=v;assert H(hi.tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c'
out=Path('/tmp/direct-display0730');manifest=json.load(open(out/'manifest.json'));face=p['sourceFaces'].astype('<u4');fb=face.tobytes();vb=hi.tobytes();(out/'trap.u32').write_bytes(fb);(out/'trap87.f32').write_bytes(vb)
for mode in ['base','candidate']:
 manifest['rows'].append({'mode':mode,'kind':'trap','v':'trap87.f32','f':'trap.u32','vSHA':H(vb),'fSHA':H(fb),'vertices':len(hi),'faces':len(face)})
manifest['scope']=__doc__;manifest['releaseReady']=False;(out/'manifest.json').write_text(json.dumps(manifest,indent=2))
print('exact native trap appended',H(vb),H(fb))
