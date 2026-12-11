"""Compare source mesh conditioning with strains in the exact certified samples."""
import hashlib
import json
from pathlib import Path

import numpy as np

def edges(nodes, simplices):
    z=nodes[simplices]
    return (z[:, 1:] - z[:, :1]).transpose(0, 2, 1)

def singular(matrix):
    return np.linalg.svd(matrix, compute_uv=False)

root=Path('test-results')
archive=root/'previous'/'45-52-blocks.npz'
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='68c40db1c2b0d34aa03d597fddbfd5a06724083e3373d9c15800248baef064a9'
with np.load(root/'pilot/reference/cage.npz', allow_pickle=False) as c:
    rest, faces, classes, tets=[c[k] for k in ('nodes','sourceFaces','classes','tets')]
with np.load(archive, allow_pickle=False) as a:
    assert np.array_equal(a['faces'],faces)
    angles=a['angles'].tolist()
    assert angles==[45,45.5,46,46.5,47,47.5,48,48.5]
    poses=a['nodes'].astype('f4').astype(float)

ref_tri=edges(rest,faces)
_, ref_basis=np.linalg.qr(ref_tri, mode='reduced')
inv_tri=np.linalg.inv(ref_basis)
rest_tri_s=singular(ref_tri)
rest_tet=edges(rest,tets)
rest_tet_s=singular(rest_tet)
inv_tet=np.linalg.inv(rest_tet)
rest_tet_condition=rest_tet_s[:,0]/rest_tet_s[:,-1]
patch=set([2659,2660,2662,2663,2667,2670])
last_strain=singular(edges(poses[-1],faces)@inv_tri)
interesting=np.flatnonzero((last_strain[:,1]<.25)|(last_strain[:,0]>4))
track_ids=set()
face_rows=[]
for fi in interesting:
    face=faces[fi]
    incident=np.flatnonzero(np.isin(tets,face).sum(axis=1)==3)
    neighbor=np.flatnonzero(np.isin(tets,face).any(axis=1))
    track_ids.update(incident.tolist())
    track_ids.update(neighbor.tolist())
    row=dict(face=int(fi), vertices=face.tolist(), attachmentClasses=classes[face].tolist(),
        sharesPatchedVertex=bool(patch.intersection(face.tolist())), restCenterMm=rest[face].mean(axis=0).tolist(),
        restCondition=float(rest_tri_s[fi,0]/rest_tri_s[fi,1]),
        restAreaMm2=float(np.prod(rest_tri_s[fi])*.5),
        incident=incident.tolist(), neighborCount=len(neighbor),
        incidentRestCondition=rest_tet_condition[incident].tolist(),
        maxNeighborRestCondition=float(rest_tet_condition[neighbor].max()),
        strainByPose=[singular(edges(x,faces[fi:fi+1])@inv_tri[fi:fi+1])[0].tolist() for x in poses])
    face_rows.append(row)
sel=np.array(sorted(track_ids),dtype=int)
def condition_rows(sample):
    deform=edges(sample,tets[sel])@inv_tet[sel]
    s=singular(deform)
    return dict(tets=int(len(sel)), kMin=float(s[:,-1].min()),kMax=float(s[:,0].max()),
        unstableSourceTets=int((rest_tet_condition[sel]>100).sum()), volumeMin=float(np.linalg.det(deform).min()))
stats=dict(angles=angles,faces=face_rows,sourceTetConditionP99=float(np.quantile(rest_tet_condition,.99)),
           localTets=[condition_rows(x) for x in poses], allSurfaceFaces=len(faces))
d=root/'wide-study'
d.mkdir(exist_ok=True)
(d/'surface-root.json').write_text(json.dumps(stats,indent=2))
print('EDGE_48_SURFACE_ROOT '+json.dumps(stats),flush=True)
