"""Immutable source-only coverage test of all 31 unpinned original LAT
vertices in six small disconnected islands. Include without new owner
only if existing group0 chart already certifies all required occupied
and boundary cells; otherwise certify independently or leave unadopted.
The group5 coincident opposite faces are original source topology, not
a positive-volume separate muscle. No anatomical or display acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,sys
from scipy.spatial import cKDTree
H=lambda b:hashlib.sha256(b).hexdigest()
z=np.load('research/20261229-2330/native-lat-source2330.npz');F=z['F'];grp=np.where(z['labels']==9,0,z['labels'])
P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'));a=m['files']['sourceFloat32'];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];X=np.frombuffer(b,'<f4').reshape(-1,3)
f=Path(sys.argv[1]);field=np.load(f);lo=field['lo'];n=field['n'];h=float(sys.argv[2]);source0=np.flatnonzero(grp==0);source1=np.flatnonzero(grp<=6);assert np.array_equal(source0,field['sourceIndices'])
sp=importlib.util.spec_from_file_location('occ','research/20261231-1000/material-occupancy1000.py');occ=importlib.util.module_from_spec(sp);sp.loader.exec_module(occ)
def cover(ids):
 J=np.flatnonzero(np.isin(F[:,0],ids));K=np.searchsorted(ids,F[J]);assert np.array_equal(ids[K],F[J]);return occ.occupancy(X[ids],K,lo,n,h)
r0,b0,q0=cover(source0);r1,b1,q1=cover(source1)
assert np.all(r1|~r0) and np.all(b1|~b0)
minor=grp[(np.arange(len(X)))];rows=[]
for k in range(1,7):
 I=np.flatnonzero(grp==k);J=np.flatnonzero(grp[F[:,0]]==k);tri=F[J];pos=X.astype(float)/.00555;A=pos[tri]-pos[I].mean(0);v=np.einsum('ij,ij->i',A[:,0],np.cross(A[:,1],A[:,2])).sum()/6
 _,counts=np.unique(np.sort(tri,axis=1),axis=0,return_counts=True)
 rows.append(dict(group=k,vertices=len(I),parents=len(J),signedVolumeMm3=float(v),duplicateUnorientedFaceCount=int(np.maximum(counts-1,0).sum())))
q=dict(scope=__doc__,sameRetained=bool(np.array_equal(r0,r1)),sameBoundary=bool(np.array_equal(b0,b1)),newRetainedCells=int((r1&~r0).sum()),newBoundaryCells=int((b1&~b0).sum()),newBoundaryCellIndices=np.argwhere(b1&~b0).tolist(),original=q0,withAllSixMinor=q1,rows=rows,releaseReady=False)
out=Path('research/20270101-0730/lat135-minor-island-coverage0730.json');out.write_text(json.dumps(q,indent=2));print(q,flush=True)
