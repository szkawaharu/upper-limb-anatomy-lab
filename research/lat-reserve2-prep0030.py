"""Use lossless previously reconstructed pinned native source; verify all
array hashes and exact display payload, no geometry substitution."""
from pathlib import Path
import numpy as np,json,hashlib
H=lambda b:hashlib.sha256(b).hexdigest();p=Path('research/20261229-2330/native-lat-source2330.npz');assert H(p.read_bytes())=='e497ca916dd6dc635b65f0050b39409d13deca011c44956e4269fe9ff1196828';q=np.load(p);X=q['X'];F=q['F'];ids=q['sourceVertexIDs'];labels=q['labels'];s=.00555
for a in [89,90]:
 root=Path(f'/tmp/latvisualreserve2{a}0030');root.mkdir(exist_ok=True);meta=json.load(open(f'research/20261230-0030/lat{a}-reserve2-display0030.json'))
 for n in ('X','F','sourceVertexIDs','sourceFaceIDs','labels'):assert H(q[n].tobytes())==meta['sourceArrays'][n]
 assert len(X)==113999 and len(F)==227978;archive=Path(f'research/20261230-0030/lat{a}-reserve2-display0030.npz');assert H(archive.read_bytes())==meta['archiveSHA'];p=np.load(archive);Y=(X*s).astype('<f4')
 for k in (0,7,8,9):
  v=p[f'positions{k}'];assert H(v.tobytes())==meta['positions'][f'positions{k}'];Y[labels==k]=v
 i0=np.flatnonzero(labels==0);i9=np.flatnonzero(labels==9);_,i,j=np.intersect1d(ids[i0],ids[i9],return_indices=True);assert len(i)==70 and np.array_equal(Y[i0[i]],Y[i9[j]])
 f=F.astype('<u4');assert H(Y.tobytes())==meta['fullDisplaySHA'] and H(f.tobytes())==meta['facesSHA'];(root/'lat90.f32').write_bytes(Y.tobytes());(root/'lat90.u32').write_bytes(f.tobytes());(root/'receipt.json').write_text(json.dumps(dict(kind='lat',vertices=len(Y),faces=len(f),v='lat90.f32',f='lat90.u32',vSHA=H(Y.tobytes()),fSHA=H(f.tobytes()),candidateSHA=meta['archiveSHA'],researchOnly=True)));print(a,H(Y.tobytes()),flush=True)
