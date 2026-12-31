"""Restore exact source LOD inputs from committed source-vertex indices.
Raw historical owner masks / original atlas objects restored by the
previous independent shoulder reconstruction. No display payload copy."""
from pathlib import Path
import numpy as np,json,hashlib,shutil
R=Path('research/20270101-0300');G=Path('../grid0300');D=Path('../grid1400');P=D/'trap';G.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
for m in ['upper','middle','lower']:
 t=f'{m}-lod-depth2-0300'
 q=json.load(open(R/(t+'-contact-proof0230.json')));assert H((R/(t+'.npz')).read_bytes())==q['sha']and q['rawExternalPairs']==q['retainedSameExternalPairs']
 for n in [t+'.npz',t+'-contact-proof0230.json']:shutil.copyfile(R/n,G/n)
O=G/'upper-lod-depth2-canonical0300';O.mkdir(exist_ok=True);X=np.fromfile(P/'trap-rest-mm.f64','<f8').reshape(-1,3);F=np.fromfile(P/'trap-faces.u32','<u4').reshape(-1,3);z=np.load(G/'upper-lod-depth2-0300.npz');V=X[z['sourceVertexIds']];B=z['faces'];V.tofile(O/'trap-rest-mm.f64');B.tofile(O/'trap-faces.u32');m=dict(sourceRestSHA=H(V.tobytes()),facesSHA=H(B.tobytes()),vertices=len(V),faces=len(B),sourceLOD=H((G/'upper-lod-depth2-0300.npz').read_bytes()));(O/'trap-compare-manifest.json').write_text(json.dumps(m,indent=2))
R0=Path('research/20270101-0200')
for n in ['lower-scapula-gap-a0200.npz','lower-scapula-gap-a0200-exact-material.json','lower-scapula-gap-a0200-exact-monotone.json']:shutil.copyfile(R0/n,D/n)
print('Immutable original chart source and all three LOD IDs restored')
