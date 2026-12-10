"""Diagnostic-only, fixed-pose local correction of the alternate trapezius chart."""
import json
from pathlib import Path
import numpy as np
import trimesh
from scipy.sparse import csr_matrix, diags
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import factorized
import struct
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

def sample(points, pose, mesh, margin=.05):
    """Positive-inside depths; outward displacement proposals for near points."""
    rot = Rotation.from_quat(pose['q'])
    local = (rot.inv().apply(points - pose['p']) + pose['rest']) / scale
    keep = np.flatnonzero(((local >= mesh.bounds[0] - 2*margin) & (local <= mesh.bounds[1] + 2*margin)).all(axis=1))
    signed = np.full(len(local), -1.)
    shift = np.zeros_like(local)
    for ids in np.array_split(keep, max(1, (len(keep)+127)//128)):
        if not len(ids):
            continue
        signed[ids] = trimesh.proximity.signed_distance(mesh, local[ids])
        part = ids[signed[ids] > -.5*margin]
        if len(part):
            nearest, _, triangle = trimesh.proximity.closest_point(mesh, local[part])
            goal = nearest + mesh.face_normals[triangle] * margin
            shift[part] = rot.apply(goal - local[part]) * scale
    assert np.isfinite(signed).all() and np.isfinite(shift).all()
    return signed, shift

def read_rest():
    # Exact index creation and weld policy of the displayed v58Parse routine.
    raw=Path('/tmp/edge-atlas/FMA33586.stl').read_bytes()
    count,=struct.unpack_from('<I',raw,80)
    assert len(raw)==84+50*count==2322584
    lookup,seen={},set()
    pts,counts,faces=[],[],[]
    for f in range(count):
        tri=[]
        for k in range(3):
            x,y,z=struct.unpack_from('<3f',raw,96+50*f+12*k)
            p=np.array([-(x+14)*scale,1.70+(z-1341)*scale,(y+72)*scale+.08])
            key=tuple(np.floor(p/scale+.5).astype(int))
            n=lookup.get(key)
            if n is None:
                n=len(pts);lookup[key]=n;pts.append(p);counts.append(1)
            else:
                counts[n]+=1
                pts[n]+=(p-pts[n])/counts[n]
            tri.append(n)
        key=tuple(sorted(tri))
        if len(set(tri))==3 and key not in seen:
            faces.extend(tri); seen.add(key)
    return np.asarray(pts,dtype=np.float32).astype(np.float64),faces

def metric_projector(rest, faces, fixed, soft):
    # Local/global fit of a compatible triangle deformation. Work in each
    # rest triangle's intrinsic 2D basis so sliver shear is measured, not just
    # the three edge lengths. This does not certify orientation or volume.
    f=faces
    u=rest[f[:,1]]-rest[f[:,0]]
    v=rest[f[:,2]]-rest[f[:,0]]
    length=np.linalg.norm(u,axis=1)
    h=np.linalg.norm(np.cross(u,v),axis=1)/np.maximum(length,1e-15)
    assert np.all((length>1e-8)&(h>1e-8))
    tang=np.sum(u*v,axis=1)/length
    sx=np.sqrt(length*h)
    xx=np.stack([-1/length,1/length,np.zeros(len(f))],axis=1)
    yy=np.stack([(tang/length-1)/h,-tang/(length*h),1/h],axis=1)
    rows=np.arange(2*len(f)).reshape(-1,1).repeat(3,axis=1)
    cols=np.repeat(f,2,axis=0)
    mat=np.stack([xx,yy],axis=1).reshape(-1,3)
    w=np.repeat(sx,2)
    G=csr_matrix(((mat*w[:,None]).ravel(),(rows.ravel(),cols.ravel())),shape=(2*len(f),len(rest)))
    gf=G[:,~fixed]
    gfix=G[:,fixed]
    normal=(gf.T @ gf + diags(np.full(gf.shape[1],soft))).tocsc()
    solve=factorized(normal)
    def project(points, target):
        jac=((G @ points)/w[:,None]).reshape(-1,2,3)
        U,S,V=np.linalg.svd(jac,full_matrices=False)
        desired=((U*np.clip(S,.6,1.7)[:,None,:])@V).reshape(-1,3)*w[:,None]
        rhs=gf.T@(desired-gfix@points[fixed])+soft*target[~fixed]
        res=points.copy()
        refit=np.column_stack([solve(rhs[:,c]) for c in range(3)])
        res[~fixed]=.85*refit+.15*points[~fixed]
        return res
    return project

BARY=np.array([[1/3,1/3,1/3],[.5,.5,0],[.5,0,.5],[0,.5,.5],
               [.6,.2,.2],[.2,.6,.2],[.2,.2,.6]],dtype=float)

def face_probes(points, faces, fixed, pos, margin):
    ids=faces[:,None,:].repeat(len(BARY),axis=1).reshape(-1,3)
    w=np.tile(BARY,(len(faces),1))
    p=np.einsum('si,sij->sj',w,points[ids])
    both=[sample(p,pos[k],b,margin) for k,b in bones.items()]
    pick=np.argmax([z[0] for z in both],axis=0)
    depth=np.choose(pick,[z[0] for z in both])
    shift=np.where((pick==0)[:,None],both[0][1],both[1][1])
    can_move=w*(~fixed[ids])
    full_weight=np.sum(can_move**2,axis=1)
    live=(depth>-.5*margin)&(full_weight>1e-12)
    weighted=can_move[live]
    dirichlet_share=weighted/full_weight[live,None]
    delta=np.zeros_like(points); divisor=np.zeros(len(points))
    nodes=ids[live]
    for j in range(3):
        choose=weighted[:,j]>0
        np.add.at(delta,nodes[choose,j],shift[live][choose]*dirichlet_share[choose,j,None])
        np.add.at(divisor,nodes[choose,j],1)
    return delta/np.maximum(divisor,1)[:,None],{
        name:{'insideProbes':int((d>1e-7).sum()),'maxMm':max(0,float(d.max()))}
        for name,(d,_) in zip(bones,both)}

rest,rest_faces=read_rest()

report = []
geodesic_mm = None
for angle in (12, 15, 90):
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
    assert rest_faces==origin['faces'] and rest.shape==base.shape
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
    radius=25
    for mode,soft in (('metricLocal',1.25),('faceMargin',1.25)):
        project=metric_projector(rest,faces,fixed,soft)
        s = np.clip((geodesic_mm - 5) / (radius - 5),0,1)
        mix = 1 - s*s*(3-2*s)
        mix[fixed] = 0
        points = base + mix[:,None]*(guide-base)
        before_projection = points.copy()
        rings = 8
        for iteration in range(14):
            for _ in range(4):
                points=project(points,before_projection)
            contact = [sample(points,pos[k],m) for k,m in bones.items()]
            pick = np.argmax(np.stack([d for d,s in contact]),axis=0)
            seed = np.choose(pick,[d for d,s in contact]) > -.025
            push = np.where((pick==0)[:,None],contact[0][1],contact[1][1])
            seed &= ~fixed & (np.linalg.norm(push,axis=1)>1e-11)
            if not seed.any():
                continue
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
        interior, pre_faces=face_probes(points,faces,fixed,pos,.14)
        if mode=='faceMargin':
            for _ in range(18):
                points += .55*interior
                # Alternate with the original vertex constraints; a face-only
                # correction can otherwise push a nearby vertex inward.
                for k, m in bones.items():
                    d, push=sample(points,pos[k],m,.08)
                    active=(d>0)&~fixed
                    points[active]+=push[active]
                interior, after_faces=face_probes(points,faces,fixed,pos,.14)
        else:
            after_faces=pre_faces
        assert np.array_equal(points[fixed],base[fixed])
        assert np.allclose(points[fixed],o[fixed],atol=1e-8,rtol=0)
        now = depths(points)
        state = {k: dict(inside=int((v>1e-7).sum()), movableInside=int(((v>1e-7)&~fixed).sum()),
                         fixedInside=int(((v>1e-7)&fixed).sum()), maxMm=max(0,float(v.max())),
                         maxIncreaseMm=float(np.max(np.maximum(v,0)-np.maximum(old[k],0))),
                         newInside=int(((v>1e-7)&(old[k]<=1e-7)).sum()))
                 for k,v in now.items()}
        entry = dict(angle=angle,mode=mode,guideRadiusMm=radius,rings=rings,discreteOnly=True,rigidSupersetCount=int(fixed.sum()),
                     guideDisplacementMaxMm=float(np.linalg.norm(before_projection-base,axis=1).max()/scale),
                     contactProjectionMaxMm=float(np.linalg.norm(points-before_projection,axis=1).max()/scale),
                     faceProbeBefore=pre_faces,faceProbeAfter=after_faces,bones=state)
        report.append(entry)
        print('EDGE_LOCAL_CONTACT '+json.dumps(entry),flush=True)
        frame = {**origin,'pts':points.tolist()}
        (out/f'{mode}-{angle}.json').write_text(json.dumps(frame,separators=(',',':')))
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
