"""Exact source cut/map output shape checks; existing stock proxy owners only."""
from pathlib import Path
import numpy as np, json, hashlib
D=Path('research/20270101-0830'); P=Path('../grid0830/serratus'); C=Path('../grid0830/serratus135-cpp')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
N=124319
X=np.fromfile(C/'mapped-source-mm.bin','<f8').reshape(-1,3); Y=np.fromfile(C/'mapped-decoded.bin','<f8').reshape(-1,3)
H=np.fromfile(C/'mapped-hi.bin','<f4').reshape(-1,3); L=np.fromfile(C/'mapped-lo.bin','<f4').reshape(-1,3)
F=np.fromfile(C/'cut-faces.bin','<u4').reshape(-1,3); P0=np.fromfile(C/'cut-parents.bin','<u4')
static=np.fromfile(P/'proxyStatic.bin','u1').astype(bool)
source=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3); sw=np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3)
assert np.array_equal(X[:N],source) and np.array_equal(Y,H.astype('f8')+L)
edge_bad=area_bad=deg=0; er_min=ar_min=float('inf'); er_max=ar_max=0.
for i in range(0,len(F),30000):
 f=F[i:i+30000]; a=X[f]; b=Y[f]/.00555
 ea=np.linalg.norm(a[:,[1,2,0]]-a,axis=-1); eb=np.linalg.norm(b[:,[1,2,0]]-b,axis=-1)
 aa=np.linalg.norm(np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0]),axis=-1); ab=np.linalg.norm(np.cross(b[:,1]-b[:,0],b[:,2]-b[:,0]),axis=-1)
 deg+=int(np.count_nonzero((aa==0)|(ab==0))); er=eb/ea; ar=ab/aa
 edge_bad+=int(np.count_nonzero(np.any((er<.5)|(er>2),axis=1)));area_bad+=int(np.count_nonzero((ar<.5)|(ar>2)))
 er_min=min(er_min,float(er.min()));er_max=max(er_max,float(er.max()));ar_min=min(ar_min,float(ar.min()));ar_max=max(ar_max,float(ar.max()))
owner_diff=np.count_nonzero(np.any(H[:N][static]!=sw[static].astype('f4'),axis=1))
r={'scope':__doc__,'sourceVertices':N,'originalFaces':248638,'childFaces':len(F),'cutVertices':len(X),'sourceOriginalExact':True,'decodedExact':True,'proxyStaticVertices':int(static.sum()),'proxyHighMismatches':int(owner_diff),'proxyDecodedMaxMm':float(np.max(np.linalg.norm(Y[:N][static]-sw[static],axis=1))/.00555),'edgeFailFaces':edge_bad,'areaFailFaces':area_bad,'degenerate':deg,'edgeMinMax':[er_min,er_max],'areaMinMax':[ar_min,ar_max],'hashes':{p.name:sha(p) for p in C.glob('*.bin')},'releaseReady':False}
(D/'serratus135-source-map-receipt0830.json').write_text(json.dumps(r,indent=2));print(r)
