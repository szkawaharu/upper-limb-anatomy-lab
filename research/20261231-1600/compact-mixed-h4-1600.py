"""Lossless exact H4 coefficient recovery relative to immutable H8
base; omit redundant raw position cache. Verify compact NPZ hash and
field bytes; independently recertify compact geometry before use."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path('../grid1400');R=Path('research/20261231-1600');B=Path('research/20261231-1530');base='middle-separate-a105-h8-warm1530-ray3-boneguard1530-boneguard1530';tag=sys.argv[2];H=lambda b:hashlib.sha256(b).hexdigest();w=np.load(B/(base+'-compact.npz'));p=R/(tag+'-patch.npz');m=R/(tag+'-recovery.json');out=D/(tag+'-compact.npz')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
def warm(lo,n,h):
 node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;j,v=weights(node,w['lo'],w['n'],float(w['step']));return np.einsum('ij,ijk->ik',v,w['field'][j])
def save(z,y):np.savez_compressed(out,lo=z['lo'],n=z['n'],step=z['step'],field=y,referenceRotation=z['referenceRotation'],pinScapula=z['pinScapula'],nullspaceBasis=z['nullspaceBasis'])
if sys.argv[1]=='pack':
 full=D/(tag+'.npz');z=np.load(full);y=warm(z['lo'],z['n'],float(z['step']));i=np.flatnonzero(np.any(y!=z['field'],axis=1));y[i]=z['field'][i];assert np.array_equal(y,z['field']);save(z,y)
 np.savez_compressed(p,lo=z['lo'],n=z['n'],step=z['step'],referenceRotation=z['referenceRotation'],pinScapula=z['pinScapula'],nullspaceBasis=z['nullspaceBasis'],patchIndex=i,patchValues=z['field'][i]);m.write_text(json.dumps(dict(baseTag=base,baseFieldSHA=H(w['field'].tobytes()),patchSHA=H(p.read_bytes()),originalNPZSHA=H(full.read_bytes()),compactNPZSHA=H(out.read_bytes()),fieldSHA=H(y.tobytes()),patchedNodes=len(i),allNodes=len(y)),indent=2));print(m.read_text())
else:
 r=json.load(open(m));assert r['baseFieldSHA']==H(w['field'].tobytes())and r['patchSHA']==H(p.read_bytes());z=np.load(p);y=warm(z['lo'],z['n'],float(z['step']));y[z['patchIndex']]=z['patchValues'];assert H(y.tobytes())==r['fieldSHA'];save(z,y);assert H(out.read_bytes())==r['compactNPZSHA'];print('restored exact',r['compactNPZSHA'])
