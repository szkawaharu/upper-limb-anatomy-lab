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
geometry = Path('test-results/face-geometry')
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

BARY=np.array([[1/3,1/3,1/3],[.5,.5,0],[.5,0,.5],[0,.5,.5],[.6,.2,.2],[.2,.6,.2],[.2,.2,.6]])
def contacts(p,f,pos,support,fixed):
    w=np.tile(BARY,(len(f),1))
    ids=np.repeat(f,len(BARY),axis=0)
    nodes=np.flatnonzero(support&~fixed)
    samples=np.concatenate([p[nodes],np.einsum('si,sij->sj',w,p[ids])])
    nv=len(nodes)
    vel=np.zeros_like(p); den=np.zeros(len(p)); report={}
    share=w*support[ids]*(~fixed[ids])
    total=np.sum(share**2,axis=1)
    for key,m in bones.items():
        dep,push=sample(samples,pos[key],m,.12)
        opt=dep[:nv]>-.03
        vel[nodes[opt]]+=push[:nv][opt]
        den[nodes[opt]]+=1
        live=(dep[nv:]>-.03)&(total>1e-12)
        for j in range(3):
            ok=live&(share[:,j]>0)
            a=ids[ok,j]; weight=share[ok,j]/total[ok]
            np.add.at(vel,a,push[nv:][ok]*weight[:,None]); np.add.at(den,a,1)
        z=np.maximum(dep,0)
        report[key]=(int((z>1e-7).sum()),float(z.max(initial=0)),float(z@z))
    return vel/np.maximum(den,1)[:,None],report

def cap(x,lim):
    return x*np.minimum(1,lim*scale/np.maximum(np.linalg.norm(x,axis=1),1e-15))[:,None]

read=lambda p: json.loads(p.read_text())
patches=read(Path('test-results/patches/patch-report.json'))
rows=[]
for angle in (15,90):
    frame=read(geometry/f'metricLocal-{angle}.json')
    shape=np.array(frame['pts']); old=read(src/f'original-{angle}.json'); ref=np.array(old['pts'])
    variants=[read(src/f'{m}-{angle}.json') for m in ('axis0','axis2','weightArc','smoothLane','smoothChart')]
    assert all(all(v[k]==old[k] for k in ('faces','anchors','scapula','atlasScale')) for v in [frame,*variants])
    fixed=np.logical_and.reduce([np.max(np.abs(np.array(v['pts'])-ref),axis=1)<=1e-8 for v in variants])
    assert np.allclose(shape[fixed],ref[fixed],rtol=0,atol=1e-8)
    f=np.array(frame['faces']).reshape(-1,3)
    e=np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]); i,j=np.unique(np.concatenate([e,e[:,::-1]]),axis=0).T
    length=np.maximum(np.linalg.norm(shape[i]-shape[j],axis=1)/scale,1e-10)
    graph=csr_matrix((length,(i,j)),shape=(len(shape),len(shape)))
    pos={'b':frame['anchors']['b'],'scapula':frame['scapula']}
    seeds=np.unique([v for p in patches if p['angle']==angle and p['surface'] in ('clavicle','scapula')
                     for c in p['clusters'] for v in c['orderedVertexIds']])
    assert len(seeds)>0
    dist=dijkstra(graph,directed=False,indices=seeds,min_only=True,limit=18.)
    support=(dist<12)&~fixed; smooth_weight=np.clip((12-dist)/7,0,1)
    focus=f[np.any(dist[f]<17,axis=1)]
    mask=support[i]&support[j]
    adj=csr_matrix((np.ones(mask.sum()),(i[mask],j[mask])),shape=graph.shape)
    smooth=diags(1/np.maximum(np.asarray(adj.sum(1)).ravel(),1)) @ adj
    p=shape.copy(); vel,start=contacts(p,focus,pos,support,fixed); stats=start
    score=lambda s:s['b'][2]+s['scapula'][2]
    accepted=0
    for _ in range(22):
        step=cap((.65*vel+.35*(smooth@vel))*smooth_weight[:,None],.5)
        if np.max(np.linalg.norm(step,axis=1))<1e-9: break
        for dt in (1.,.5,.25,.125):
            q=shape+cap(p-shape+dt*step,5.)
            new_v,obs=contacts(q,focus,pos,support,fixed)
            if obs['scapula'][1]<=start['scapula'][1]+1e-6 and score(obs)<score(stats)-1e-8:
                p,stats,vel=q,obs,new_v; accepted+=1; break
        else: break
    assert np.array_equal(p[fixed],shape[fixed]) and np.isfinite(p).all()
    (out/f'jointLocal-{angle}.json').write_text(json.dumps({**frame,'pts':p.tolist()},separators=(',',':')))
    (out/f'metricLocal-{angle}.json').write_text(json.dumps(frame,separators=(',',':')))
    item=dict(angle=angle,accepted=accepted,movableNodes=int(support.sum()),focusFaces=len(focus),
              probeBefore=start,probeAfter=stats,maxShiftMm=float(np.linalg.norm(p-shape,axis=1).max()/scale))
    rows.append(item); print('EDGE_JOINT_LOCAL '+json.dumps(item),flush=True)
(out/'joint-local.json').write_text(json.dumps(rows,indent=2)+'\n')
