"""Estimate full native static adaptive tetra subdivision complexity and
material ratio risk, with original source barycentric rest retained.
No changed mesh is adopted by this diagnostic."""
from pathlib import Path
import numpy as np,ctypes as C,json,hashlib,sys
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(np.uint32);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load('../results/serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;G=q['faces'].astype(np.uint32);B=q['positionsF32'];raw=np.r_[L,B];p=np.load(D/'localarap-risk-revert-40800.npz');raw[p['index']]=p['position'];x=np.r_[X,Y];y=raw.astype(float)/S;ff=np.r_[F,G+len(L)].astype(np.uint32);lab=np.r_[labels,np.full(len(B),10)].astype(np.int32)
tag=sys.argv[1]if len(sys.argv)>1 else 'ambient-6-0.2-strict';grid=np.load(O/(tag+'-grid0830.npz'));z=np.ascontiguousarray(grid['displacement'],dtype=np.float64);assert not z[grid['fixed'].astype(bool)].any();sh=np.ascontiguousarray(grid['gridShape'],dtype=np.int32);org=np.ascontiguousarray(grid['origin'],dtype=np.float64);h=float(grid['spacing']);o=np.zeros((11,18),float);diag=np.zeros((len(ff),4),float);lib=C.CDLL(str((O/'ambient-subdivision-inventory0830.so').resolve()));fn=lib.inventory
a64=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');u32=np.ctypeslib.ndpointer(np.uint32,flags='C_CONTIGUOUS');i32=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
fn.argtypes=[a64,a64,u32,C.c_long,i32,a64,i32,a64,C.c_double,C.c_double,a64,a64];fn(x,y,ff,len(ff),lab,z,sh,org,h,S,o,diag)
keys=['originalFaces','gridTouchedFaces','pieces','splitFaces','areaCoverageFailures','maxAbsAreaCoverageMm2','priorSubedgeBad','priorSubareaBad','priorCollapsed','newSubedgeBad','newSubareaBad','newCollapsed','newlyViolatingPieces','priorMappedVolume','newMappedVolume','maxChordErrorMm','maxPiecesPerFace','float32Collapsed']
rows=[dict(part=i,**{k:(float(v)if j in [5,13,14,15]else int(v))for j,(k,v)in enumerate(zip(keys,row))}) for i,row in enumerate(o) if row[0]]
r={'scope':__doc__,'tag':tag,'rows':rows,'totalOriginalFaces':int(o[:,0].sum()),'totalPieces':int(o[:,2].sum()),'coverageFailures':int(o[:,4].sum()),'newlyViolatingPieces':int(o[:,12].sum()),'float32Collapsed':int(o[:,17].sum()),'releaseReady':False};r['adaptiveThresholds']=[{'thresholdMm':t,'faces':int((diag[:,0]>t).sum()),'estimatedPieces':int(len(ff)+np.sum(diag[diag[:,0]>t,1]-1)),'newlyViolatingPieces':int(diag[diag[:,0]>t,2].sum()),'float32Collapsed':int(diag[diag[:,0]>t,3].sum())}for t in [.005,.01,.02,.05,.1,.2,.3]]
np.savez_compressed(O/'ambient-subdivision-face-diagnostics0830.npz',diagnostics=diag)
(O/'ambient-subdivision-inventory0830.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
