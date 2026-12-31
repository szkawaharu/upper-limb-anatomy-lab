"""Canonical exact affine conversion of original Float32 atlas coordinates
to model-world mm, rather than partitioning binary64 world roundoff.
This does not change any source vertex, source face or proxy owner; it
prevents spurious microscopic clipping cells when rational grid planes
should coincide. Exact source input, transformations and output verified."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib
P=Path('../grid0830/serratus');r=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest();raw=(P/'rawAtlas.bin').read_bytes();assert H(raw)==r['files']['rawAtlas']['sha'];X=np.frombuffer(raw,'<f8').reshape(-1,3);S=Q(111,20000)
def mm(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
M=np.array([[float(x)for x in mm(v)]for v in X],'<f8');world=np.array([[float(x*S)for x in mm(v)]for v in X],'<f8');approx=np.fromfile(P/'sourceWorld.bin','<f8').reshape(-1,3);assert np.max(np.abs(world-approx))<2e-15
(P/'canonicalSourceMm.bin').write_bytes(M.tobytes());(P/'canonicalSourceWorld.bin').write_bytes(world.tobytes())
q={'scope':__doc__,'rawAtlasSHA':H(raw),'canonicalSourceMmSHA':H(M.tobytes()),'canonicalSourceWorldSHA':H(world.tobytes()),'approxWorldSHA':H(approx.tobytes()),'maxApproxWorldDiff':float(np.max(np.abs(world-approx))),'vertices':len(X),'scale':'111/20000','transformMm':['-(a+14)','(17/10)/(111/20000)+c-1341','b+72+(2/25)/(111/20000)'],'releaseReady':False}
(P/'canonical-source-receipt.json').write_text(json.dumps(q,indent=2));print(q)
manifest=json.load(open(P/'manifest.json'));manifest['files']['sourceFloat32']={'file':'rawAtlas.bin','sha256':H(raw),'dtype':'<f8','shape':[len(X),3]};(P/'canonical-manifest.json').write_text(json.dumps(manifest))
