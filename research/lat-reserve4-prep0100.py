"""Reconstruct previous 88-degree source and candidate from exact sparse delta;
verify source, both endpoint array hashes, final display, and seam."""
from pathlib import Path
import numpy as np,json,hashlib
H=lambda b:hashlib.sha256(b).hexdigest()
q=np.load('research/20261229-2330/native-lat-source2330.npz')
meta=json.load(open('research/20261230-0100/lat88-reserve4-display0100.json'))
assert H(Path('research/20261229-2330/native-lat-source2330.npz').read_bytes())==meta['sourceArchive']
for n,h in meta['sourceArrays'].items():assert H(q[n].tobytes())==h
p=Path('research/20261230-0030/reverse-88-quadratic3_0030.npz')
d=Path('research/20261230-0100/reserve4-linear-delta0100.npz')
assert H(p.read_bytes())==meta['oldArchive'] and H(d.read_bytes())==meta['deltaArchive']
old=np.load(p);di=np.load(d);kinds=[0,7,8,9];counts=[len(old[f'positions{k}']) for k in kinds];V=np.concatenate([old[f'positions{k}'] for k in kinds]);W=V.copy();W[di['index']]+=2*di['velocity'];X=q['X'];labels=q['labels'];ids=q['sourceVertexIDs'];F=q['F'];f=F.astype('<u4');assert H(f.tobytes())==meta['facesSHA']
root=Path('/tmp/latvisualreserve4880100');root.mkdir(exist_ok=True)
(root/'lat88.u32').write_bytes(f.tobytes())
payload={}
for mode,A in [('baseline',V),('repaired',W)]:
 Y=(X*.00555).astype('<f4');o=0
 for k,n in zip(kinds,counts):
  v=(A[o:o+n]*.00555).astype('<f4');assert H(v.tobytes())==meta[mode]['sheets'][str(k)];Y[labels==k]=v;o+=n
 assert H(Y.tobytes())==meta[mode]['displaySHA']
 i0=np.flatnonzero(labels==0);i9=np.flatnonzero(labels==9);_,i,j=np.intersect1d(ids[i0],ids[i9],return_indices=True);assert len(i)==70 and np.array_equal(Y[i0[i]],Y[i9[j]])
 vn=mode+'.f32';(root/vn).write_bytes(Y.tobytes());payload[mode]=[dict(kind='lat',vertices=len(Y),faces=len(f),v=vn,f='lat88.u32',vSHA=H(Y.tobytes()),fSHA=H(f.tobytes()),researchOnly=True)]
(root/'receipt.json').write_text(json.dumps(payload));print('EXACT',payload)
