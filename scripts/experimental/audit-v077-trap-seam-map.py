"""Register the two neutral surface tessellations without changing either mesh."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import trimesh

POS = '0ed2316db1a6d7d211af6676d214650417187ece09ed0df086b65d8ce1d2675c'
MANIFEST = '05a99ed1b91136b2e7e0d831eb0ecd6d086a290e785eae46372b81302221bc4c'

def sha(b):
    return hashlib.sha256(b).hexdigest()

def map_surface(source, faces, target):
    triangles = source[faces]
    area_vectors = np.cross(triangles[:,1]-triangles[:,0],triangles[:,2]-triangles[:,0])
    eligible = np.flatnonzero(np.linalg.norm(area_vectors,axis=1) > 1e-12)
    assert len(eligible) > 0
    m = trimesh.Trimesh(vertices=source,faces=faces[eligible],process=False)
    tri, bcs, distances = [], [], []
    for start in range(0,len(target),256):
        q = target[start:start+256]
        p,d,i = trimesh.proximity.closest_point(m,q)
        face_ids = eligible[i]
        b = trimesh.triangles.points_to_barycentric(triangles[face_ids],p)
        assert np.isfinite(b).all() and np.min(b) >= -1e-7 and np.max(b) <= 1+1e-7
        b = np.clip(b,0,1)
        b /= b.sum(axis=1)[:,None]
        np.testing.assert_allclose(np.einsum('ij,ijk->ik',b,triangles[face_ids]), p, atol=1e-6,rtol=0)
        tri.extend(face_ids)
        bcs.extend(b)
        distances.extend(d)
    return np.asarray(tri),np.asarray(bcs),np.asarray(distances)

def stats(d):
    return {'n':len(d),'p50Mm':float(np.quantile(d,.5)),'p95Mm':float(np.quantile(d,.95)),
            'p99Mm':float(np.quantile(d,.99)),'maxMm':float(np.max(d))}

def self_test():
    src = np.array([[0,0,0],[2,0,0],[0,3,0],[0,0,2]], dtype=float)
    faces = np.array([[0,1,1],[0,1,2],[1,3,2],[0,2,3],[0,3,1]])
    _,bc,d = map_surface(src,faces,np.array([[.4,.9,-.125],[.5,.3,-.5]]))
    np.testing.assert_allclose(bc,[[.5,.2,.3],[.65,.25,.1]],atol=1e-12)
    np.testing.assert_allclose(d,[.125,.5],atol=1e-12)
    print('V077_TRAP_SEAM_MAP_ANALYTIC_PASS')

def audit(browser,bundle,out):
    raw = browser.read_bytes()
    manifest_bytes = (bundle/'manifest.json').read_bytes()
    frame_bytes = (bundle/'positions.f32le').read_bytes()
    assert sha(frame_bytes)==POS and sha(manifest_bytes)==MANIFEST
    m = json.loads(manifest_bytes)
    s = json.loads(raw)
    assert s['schema']=='v077/edge-contact-input/1'
    frames = {r['angle']:r for r in s['samples']}
    assert list(frames)==[0,9,10,11,30]
    scale = m['coordinates']['worldUnitsPerMm']
    center = np.asarray(m['coordinates']['worldCenter'],dtype=float)/scale
    points = np.frombuffer(frame_bytes,dtype='<f4').reshape(53,23187,3).astype(float)+center
    ref = {r['degrees']:points[r['frameOrdinal']] for r in m['paths']['outbound']}
    for p in frames.values():
        assert p['scale']==scale==.00555
    base = lambda a: np.asarray(frames[a]['positions'],dtype=float).reshape(13455,3)/scale
    faces = np.asarray(frames[0]['faces'], dtype=np.int64).reshape(-1,3)
    assert faces.min()>=0 and faces.max()<len(base(0))
    ids,bary,neutral = map_surface(base(0),faces,ref[0])
    mapped9 = np.einsum('ij,ijk->ik',bary,base(9)[faces[ids]])
    mismatch = np.linalg.norm(ref[9]-mapped9,axis=1)
    fixed = np.asarray(frames[0]['fixed'],dtype=np.int64)
    wholly_on_fixed = np.all(np.isin(faces[ids],fixed)|(bary<=1e-9),axis=1)
    report = dict(browserSha256=sha(raw),positionSha256=POS,neutralPointToSurface=stats(neutral),
                  projectedSamePointGapAt9=stats(mismatch),
                  fullyFixedLegacyFaceVertices=int(wholly_on_fixed.sum()),
                  mappingIsAnatomicalCorrespondence=False,productAccepted=False)
    if wholly_on_fixed.any():
        report['projectedGapAt9AmongLegacyFixed']=stats(mismatch[wholly_on_fixed])
    out.mkdir(parents=True,exist_ok=True)
    (out/'seam-map-report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    np.savez_compressed(out/'seam-map.npz',face_ids=ids,barycentric=bary,
                        neutral_distance_mm=neutral,projected_gap9_mm=mismatch)
    print('V077_TRAP_SEAM_MAP '+json.dumps(report),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true')
    p.add_argument('browser',nargs='?',type=Path)
    p.add_argument('bundle',nargs='?',type=Path)
    p.add_argument('out',nargs='?',type=Path)
    a=p.parse_args()
    if a.self_test:
        self_test()
    else:
        audit(a.browser,a.bundle,a.out)
