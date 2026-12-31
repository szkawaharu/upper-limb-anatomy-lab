"""Lossless compact H4 field recovery from saved nested H8 coefficients
and exact changed node values; no recomputation of fit or owner data.
Use pack/restore and verify immutable field and file hashes."""
from pathlib import Path
import sys,json,hashlib,numpy as np
R=Path('research/20261231-1530');D=Path('../grid1400');base='middle-separate-a105-h8-warm1530-ray3-boneguard1530-boneguard1530';tag=sys.argv[2]if len(sys.argv)>2 else 'middle-a105-h4-nullfit1530';H=lambda b:hashlib.sha256(b).hexdigest()
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
w=np.load(R/(base+'-compact.npz'))
def warm(lo,n,h):
 node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;j,v=weights(node,w['lo'],w['n'],float(w['step']));return np.einsum('ij,ijk->ik',v,w['field'][j])
p=R/(tag+'-patch.npz');m=R/(tag+'-recovery.json');out=D/(tag+'.npz')
if sys.argv[1]=='pack':
 z=np.load(out);y=warm(z['lo'],z['n'],float(z['step']));i=np.flatnonzero(np.any(y!=z['field'],axis=1));y[i]=z['field'][i];assert np.array_equal(y,z['field'])
 np.savez_compressed(p,lo=z['lo'],n=z['n'],step=z['step'],referenceRotation=z['referenceRotation'],pinScapula=z['pinScapula'],nullspaceBasis=z['nullspaceBasis'],patchIndex=i,patchValues=z['field'][i])
 m.write_text(json.dumps(dict(baseTag=base,baseFieldSHA=H(w['field'].tobytes()),patchSHA=H(p.read_bytes()),targetSHA=H(out.read_bytes()),fieldSHA=H(y.tobytes()),patchedNodes=len(i),allNodes=len(y)),indent=2))
 print(m.read_text())
else:
 r=json.load(open(m));assert r['baseFieldSHA']==H(w['field'].tobytes())and r['patchSHA']==H(p.read_bytes());z=np.load(p);y=warm(z['lo'],z['n'],float(z['step']));y[z['patchIndex']]=z['patchValues'];assert H(y.tobytes())==r['fieldSHA'];temp=D/(tag+'-restored.npz');np.savez_compressed(temp,lo=z['lo'],n=z['n'],step=z['step'],field=y,referenceRotation=z['referenceRotation'],pinScapula=z['pinScapula'],nullspaceBasis=z['nullspaceBasis']);assert H(temp.read_bytes())==r['targetSHA'];print('restored exact',r['targetSHA'])
