"""Use same static-constrained fitted field; independently recompute
occupancy for canonical exact atlas affine geometry. No change to field
coefficients or static/source constraints; recertify exact material."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
P=Path('../grid0830/serratus');O=Path('../grid0830');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(P/'canonical-source-receipt.json'));raw=np.fromfile(P/'rawAtlas.bin','<f8').reshape(-1,3);assert H(raw.tobytes())==r['rawAtlasSHA'];F=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);world=np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3);assert H(world.tobytes())==r['canonicalSourceWorldSHA'];proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool)
z=np.load(O/'serratus-static-chart-h12.npz');q=json.load(open(O/'serratus-static-chart-h12.json'));assert H(z['field'].tobytes())==q['fieldSHA'];s=importlib.util.spec_from_file_location('occ','research/20261231-1300/canonical-serratus-occupancy1300.py');occ=importlib.util.module_from_spec(s);s.loader.exec_module(occ);m,b,cert=occ.occupancy(raw,F,z['lo'],z['n'],float(z['step']))
p=z['position'].copy();p[proxy]=world[proxy].astype('<f4');d={k:z[k]for k in z.files};d.update(position=p,retained=m,boundary=b)
f=O/'serratus-canonical-chart-h12.npz';np.savez_compressed(f,**d);q.update(label='serratus-canonical-chart-h12',fileSHA=H(f.read_bytes()),positionSHA=H(p.tobytes()),occupancy=cert,canonicalSourceReceipt=r,canonicalAddedCells=int((m&~z['retained']).sum()),canonicalRemovedCells=int((z['retained']&~m).sum()),canonicalAddedBoundary=int((b&~z['boundary']).sum()),canonicalRemovedBoundary=int((z['boundary']&~b).sum()),releaseReady=False)
(O/'serratus-canonical-chart-h12.json').write_text(json.dumps(q,indent=2));print({k:q[k]for k in ['label','canonicalAddedCells','canonicalRemovedCells','canonicalAddedBoundary','canonicalRemovedBoundary']})
