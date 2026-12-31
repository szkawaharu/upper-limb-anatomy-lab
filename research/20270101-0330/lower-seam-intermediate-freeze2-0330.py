"""Conservative computational freeze of field-change support on all
new-contact and reciprocal-worsening material parents at actual archived
134.5/134.75 intermediate poses. These are NOT new anatomical owners.
Immutable source owner array remains unchanged; repeat all exact tests."""
from pathlib import Path
import numpy as np,json,hashlib
G=Path('../grid0330');R=Path('../grid0300');D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();z=np.load(D/'lower-scapula-gap-a0200.npz')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
out=set(json.load(open(G/'lower-seam-intermediate-temp-freeze0330.json'))['temporaryFreezeNodes']);rows=[]
for a in [134.5,134.75]:
 t=f'lower-seam-intermediate-interguard-a{a:g}-0330';q=json.load(open(R/(t+'-pairdiff0300.json')));rp=json.load(open(R/(t+'-recip-muscles0300.json')));P=D/(t+'-part');r=json.load(open(P/'receipt.json'))
 def rd(fn,typ,hs,dim=3):
  b=(P/f'lower-{fn}.bin').read_bytes();assert H(b)==r[hs];return np.frombuffer(b,typ).reshape(-1,dim)
 X=rd('source-mm','<f8','sourceMmSHA');F=rd('faces','<u4','facesSHA');pa=rd('parents','<u4','parentSHA',1).ravel()
 parents={p[0] for v in q['rows'] for p in v['addedPairs']}|set(rp['rawNearestParents'])|set(rp['lodNearestParents'])
 ix=np.flatnonzero(np.isin(pa,sorted(parents)));v=np.unique(F[ix]);p=X[v];j,w=weights(p,z['lo'],z['n'],float(z['step']));nodes=np.unique(j[w>1e-12]);out.update(nodes.tolist());rows.append(dict(angle=a,sourceParents=sorted(parents),childFaces=len(ix),additionalNodes=len(set(nodes)-set(z['pinTrunk'])),worsened=rp['totals']['worsened'] if 'totals' in rp else None))
r=dict(scope=__doc__,sourceOwnerNodes=z['pinTrunk'].tolist(),temporaryFreezeNodes=sorted(out-set(z['pinTrunk'])),rows=rows,releaseReady=False)
(G/'lower-seam-intermediate-temp-freeze2-0330.json').write_text(json.dumps(r,indent=2));print(len(r['temporaryFreezeNodes']),rows,flush=True)
