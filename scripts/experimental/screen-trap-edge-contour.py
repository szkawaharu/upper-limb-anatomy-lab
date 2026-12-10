"""Diagnostic-only, fixed-pose local correction of the alternate trapezius chart."""
import json
from pathlib import Path
import numpy as np
import trimesh
from scipy.sparse import csr_matrix, diags
from scipy.sparse.csgraph import dijkstra
from scipy.spatial.transform import Rotation

src = Path('test-results/chart-frames')
out = Path('test-results/contact-frames')
out.mkdir(parents=True, exist_ok=True)
scale = .00555
bones = {}
for key, file in [('b', 'FMA13322'), ('scapula', 'FMA13395')]:
    mesh = trimesh.load_mesh('/tmp/edge-atlas/' + file + '.stl', process=True)
    assert mesh.is_winding_consistent and mesh.is_watertight and mesh.volume > 0
    a = mesh.vertices - [-14, -72, 1341]
    mesh.vertices = np.c_[-a[:, 0], a[:, 2] + 1.70/scale, a[:, 1] + .08/scale]
    assert mesh.volume > 0 and mesh.is_winding_consistent
    bones[key] = mesh

def sample(points, pose, mesh):
    """Positive-inside depths; outward displacement proposals for near points."""
    rot = Rotation.from_quat(pose['q'])
    local = (rot.inv().apply(points - pose['p']) + pose['rest']) / scale
    keep = np.flatnonzero(((local >= mesh.bounds[0] - .1) & (local <= mesh.bounds[1] + .1)).all(axis=1))
    signed = np.full(len(local), -1.)
    shift = np.zeros_like(local)
    for ids in np.array_split(keep, max(1, (len(keep)+127)//128)):
        if not len(ids):
            continue
        signed[ids] = trimesh.proximity.signed_distance(mesh, local[ids])
        part = ids[signed[ids] > -.025]
        if len(part):
            nearest, _, triangle = trimesh.proximity.closest_point(mesh, local[part])
            goal = nearest + mesh.face_normals[triangle] * .05
            shift[part] = rot.apply(goal - local[part]) * scale
    assert np.isfinite(signed).all() and np.isfinite(shift).all()
    return signed, shift

report = []
geodesic_mm = None
for angle in (12, 15, 16, 90):
    variants = {mode: json.loads((src/f'{mode}-{angle}.json').read_text())
                for mode in ('original','weightArc','smoothLane','smoothChart','axis0','axis2')}
    origin = variants['original']
    assert all(x['atlasScale']==scale and x['faces']==origin['faces'] and
               x['anchors']==origin['anchors'] and x['scapula']==origin['scapula']
               for x in variants.values())
    o = np.array(origin['pts'])
    base = np.array(variants['axis2']['pts'])
    # All true rigid attachments lie in this unchanged set: every source variant
    # copies the same unmodified point at t=0 and t=1. Keep the larger set frozen.
    fixed = np.logical_and.reduce([np.max(np.abs(np.array(v['pts'])-o), axis=1) <= 1e-8
                                   for v in variants.values()])
    assert 0 < fixed.sum() < len(base)
    pos = {'b': origin['anchors']['b'], 'scapula': origin['scapula']}
    faces = np.array(origin['faces']).reshape(-1,3)
    edges = np.concatenate([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]])
    edges = np.unique(np.concatenate([edges,edges[:,::-1]]),axis=0)
    i,j = edges.T
    adjacency = csr_matrix((np.ones(len(i)),(i,j)),shape=(len(base),len(base)))
    row_sum = np.asarray(adjacency.sum(axis=1)).ravel()
    assert np.all(row_sum>0)
    avg = diags(1/row_sum) @ adjacency
    depths = lambda p: {k: sample(p,pos[k],m)[0] for k,m in bones.items()}
    old = depths(o)
    ref = json.loads((Path('test-results/basic-frames')/f'smoothBase-{angle}.json').read_text())
    assert ref['atlasScale']==scale and ref['faces']==origin['faces']
    assert ref['anchors']==origin['anchors'] and ref['scapula']==origin['scapula']
    guide = np.array(ref['pts'])
    if geodesic_mm is None:
        # One low-angle neighborhood, unchanged between poses.
        costs = np.linalg.norm(base[i]-base[j],axis=1)/scale
        graph = csr_matrix((costs,(i,j)),shape=(len(base),len(base)))
        geodesic_mm = dijkstra(graph,directed=False,indices=99)
    for radius in (25, 45):
        s = np.clip((geodesic_mm - 5) / (radius - 5),0,1)
        mix = 1 - s*s*(3-2*s)
        mix[fixed] = 0
        points = base + mix[:,None]*(guide-base)
        before_projection = points.copy()
        rings = 8
        for iteration in range(6):
            contact = [sample(points,pos[k],m) for k,m in bones.items()]
            pick = np.argmax(np.stack([d for d,s in contact]),axis=0)
            seed = np.choose(pick,[d for d,s in contact]) > -.025
            push = np.where((pick==0)[:,None],contact[0][1],contact[1][1])
            seed &= ~fixed & (np.linalg.norm(push,axis=1)>1e-11)
            if not seed.any():
                break
            support = seed.copy()
            for _ in range(rings):
                support |= (adjacency @ support)>0
                support &= ~fixed
            delta = np.zeros_like(points)
            delta[seed] = push[seed]
            for _ in range(4*rings):
                delta = avg @ delta
                delta[seed] = push[seed]
                delta[~support] = 0
            points += delta
        assert np.array_equal(points[fixed],base[fixed])
        assert np.allclose(points[fixed],o[fixed],atol=1e-8,rtol=0)
        now = depths(points)
        state = {k: dict(inside=int((v>1e-7).sum()), movableInside=int(((v>1e-7)&~fixed).sum()),
                         fixedInside=int(((v>1e-7)&fixed).sum()), maxMm=max(0,float(v.max())),
                         maxIncreaseMm=float(np.max(np.maximum(v,0)-np.maximum(old[k],0))),
                         newInside=int(((v>1e-7)&(old[k]<=1e-7)).sum()))
                 for k,v in now.items()}
        entry = dict(angle=angle,guideRadiusMm=radius,rings=rings,discreteOnly=True,rigidSupersetCount=int(fixed.sum()),
                     guideDisplacementMaxMm=float(np.linalg.norm(before_projection-base,axis=1).max()/scale),
                     contactProjectionMaxMm=float(np.linalg.norm(points-before_projection,axis=1).max()/scale),bones=state)
        report.append(entry)
        print('EDGE_LOCAL_CONTACT '+json.dumps(entry),flush=True)
        frame = {**origin,'pts':points.tolist()}
        (out/f'edge{radius}-{angle}.json').write_text(json.dumps(frame,separators=(',',':')))
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
