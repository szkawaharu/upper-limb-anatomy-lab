"""Construct a faster common piecewise-affine normal field directly on the sparse mesh, then restrict it to the full cut only for equivalence proof. The full mesh subdivisions
removed from an unchanged prior source triangle receive barycentric normals
of its three prior corners. Shared vertices are checked for consistency.
No geometry change; render must interpolate unnormalized values and normalize
in the fragment shader for this diagnostic."""
from pathlib import Path
import numpy as np,json,hashlib
G=Path('../grid0100');P=Path('../grid1000/sparse-payload');R=Path('research/20270101-1000')
a=np.load(G/'upper-lip-h6-base0930-source0930/source.npz');o=np.load(G/'upper-contact-h3-base0100-source0100/source.npz');m=json.load(open(P/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest()
F=a['faces'];prev=a['priorHybridChildren'];U=a['sourceMm'];F0=o['faces'];n=len(o['sourceMm']);assert np.array_equal(U[:n],o['sourceMm']) and H(F.tobytes())==m['rows'][0]['facesSHA']
K=np.fromfile(P/'retained.u32','<u4');Fs=np.fromfile(P/m['rows'][1]['f'],'<u4').reshape(-1,3);assert H(K.tobytes())==m['retainedFullVertexSHA'] and H(Fs.tobytes())==m['rows'][1]['facesSHA']
# Sparse faces in full vertex indices. Any prior face with missing full
# child triangles is a merged affine patch; all other prior faces remain.
def pack(f):
 z=np.sort(f.astype('u8'),axis=1);return (z[:,0]<<np.uint64(40))|(z[:,1]<<np.uint64(20))|z[:,2]
k0=pack(F);ks=pack(K[Fs]);assert len(np.unique(k0))==len(k0) and len(np.unique(ks))==len(ks);assert len(U)<(1<<20)
merged=np.unique(prev[~np.isin(k0,ks)]);mask=np.isin(prev,merged)
# Source parent geometry: all full subdivisions assigned within prior faces.
# Only new vertices need remapping; any original retained corner is unchanged.
pairs=np.unique(np.c_[np.repeat(prev[mask],3),F[mask].ravel()],axis=0);pairs=pairs[pairs[:,1]>=n];pa,vi=pairs.T;T=U[F0[pa]];X=U[vi];e=T[:,1]-T[:,0];f=T[:,2]-T[:,0];dx=X-T[:,0];c=np.cross(e,f);den=np.einsum('ij,ij->i',c,c);assert (den>0).all()
w1=np.einsum('ij,ij->i',np.cross(dx,f),c)/den;w2=np.einsum('ij,ij->i',np.cross(e,dx),c)/den;w=np.c_[1-w1-w2,w1,w2];recon=np.einsum('ij,ijk->ik',w,T);sourceErr=np.linalg.norm(X-recon,axis=1);assert sourceErr.max()<1e-8 and w.min()>-1e-7
N=np.zeros((len(U),3),'f8');native=np.fromfile(P/'sparse135-area-normal.bin','<f4').reshape(-1,3).astype('f8');assert len(native)==len(K);N[K]=native
assert np.array_equal(K[:n],np.arange(n)) # all prior vertices retained
values=np.einsum('ij,ijk->ik',w,N[F0[pa]])
j,first=np.unique(vi,return_index=True);match=values[first[np.searchsorted(j,vi)]]
agree=np.max(np.abs(match-values),axis=1);assert agree.max()<1e-6
out=N.copy();out[j]=values[first];sparse=out[K];assert np.array_equal(out[:n],N[:n])
# Unnormalized values explicitly retained; fragment shader normalizes.
for name,x in [('lip100135',out),('sparse135',sparse)]:
 x.astype('<f4').tofile(P/(name+'-fastcoherent-normal.bin'))
assert np.all(np.linalg.norm(out[np.unique(F)],axis=1)>0)
# Precompute only retained boundary rows; dynamic sparse runtime never needs
# the full vertex count or atan2. Store exact retained sparse indices/bary.
kept=np.isin(j,K);ids=np.searchsorted(K,j[kept]);corners=np.searchsorted(K,F0[pa[first[kept]]]);assert np.array_equal(K[corners],F0[pa[first[kept]]]);ww=w[first[kept]];assert np.all(corners<n)
np.savez_compressed(P/'sparse-coherent-boundary.npz',ids=ids.astype('<u4'),corners=corners.astype('<u4'),weights=ww.astype('<f8'));ids.astype('<u4').tofile(P/'fast-boundary-ids.u32');corners.astype('<u4').tofile(P/'fast-boundary-corners.u32');ww.astype('<f8').tofile(P/'fast-boundary-weights.f64')
report={'retainedBoundaryOverrides':len(ids),'runtimeFullMeshNeeded':False,'runtimeAngleRecomputeNeeded':False,'scope':__doc__,'fullFaces':len(F),'sparseFaces':len(Fs),'mergedPriorParents':len(merged),'fullChildrenOfMerged':int(mask.sum()),'changedNewVertexNormals':len(j),'multipleMergedParentWitnesses':len(vi)-len(j),'maxSourceReconstructMm':float(sourceErr.max()),'minBary':float(w.min()),'maxSharedNormalComponentDisagreement':float(agree.max()),'originalPriorNormalCoordinatesUnchanged':True,'minInterpolatedNormalMagnitude':float(np.linalg.norm(out[j],axis=1).min()),'releaseReady':False,'files':{x.name:H(x.read_bytes())for x in P.glob('*-fastcoherent-normal.bin')}}
(R/'source-fastcoherent-normal1000.json').write_text(json.dumps(report,indent=2));print(report)
