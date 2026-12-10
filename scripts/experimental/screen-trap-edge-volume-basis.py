"""Pose-limited feasibility test for transferring stored volume-solved displacement."""
import json, hashlib, runpy, struct
from pathlib import Path
import numpy as np
import trimesh

root=Path('test-results')
chart=root/'chart-frames'
exp=root/'deployed-preview/research/trap-preview/data'
read=lambda p: json.loads(p.read_text())
m=read(exp/'manifest.json')
assert m['productAccepted'] is False and m['previewOnly'] is True and m['side']=='right'
assert m['angles'][0]==0 and m['angles'][-1]==15
assert [m[k] for k in ['plane','neck','axial']]==[0,0,0]
scale=m['worldUnitsPerMm']; assert scale==.00555
def load(name,kind,key):
    raw=(exp/name).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==m[key]
    return np.frombuffer(raw,dtype=kind)
coarse_audit=runpy.run_path('experiment/scripts/experimental/audit-trap-edge-crossing-screen.py')
evaluate,posed_bone=coarse_audit['evaluate'],coarse_audit['posed_bone']
tri=load('triangles.u32le','<u4','trianglesSha256').reshape(-1,3)
world=load('positions.f32le','<f4','positionsSha256').astype(float).reshape((-1,m['vertexCount'],3))*scale+m['worldCenter']
assert world.shape==(len(m['angles']),23187,3) and len(tri)==m['triangleCount']==46402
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


rest,faces=read_rest()
watertight_ref=trimesh.Trimesh(vertices=world[0],faces=tri,process=False)
br=[]; dist=[]; ix=[]
for idx in np.array_split(np.arange(len(rest)),max(1,(len(rest)+63)//64)):
    near,d,f=trimesh.proximity.closest_point(watertight_ref,rest[idx])
    bary=trimesh.triangles.points_to_barycentric(watertight_ref.triangles[f],near)
    assert np.isfinite(bary).all() and bary.min()>=-1e-6
    assert np.max(np.linalg.norm(np.einsum('si,sij->sj',bary,world[0,tri[f]])-near,axis=1))<1e-8
    br.append(bary);dist.append(d/scale);ix.append(f)
br,dist,ix=np.concatenate(br),np.concatenate(dist),np.concatenate(ix)
assert len(br)==len(rest)
meta=dict(ordinaryVertices=len(rest),ordinaryTriangles=len(faces)//3,referenceVertices=len(world[0]),
          referenceTriangles=len(tri),watertightRef=bool(watertight_ref.is_watertight),nearestOffsetMm=np.quantile(dist,[0,.5,.95,.99,1]).tolist(),
          outsideOneMm=int((dist>1.).sum()),onlyKnownAngles=[12,15],notRelease=True)
res=[]
for ang in (12,15):
    orig=read(chart/f'original-{ang}.json')
    assert orig['faces']==faces and orig['atlasScale']==scale
    ori=np.array(orig['pts'])
    variants=[read(chart/f'{name}-{ang}.json') for name in ('axis0','axis2','weightArc','smoothLane','smoothChart')]
    assert all(all(v[k]==orig[k] for k in ('faces','anchors','scapula','atlasScale')) for v in variants)
    fixed=np.logical_and.reduce([np.max(np.abs(np.array(v['pts'])-ori),axis=1)<=1e-8 for v in variants])
    now=world[m['angles'].index(ang)]
    proposed=rest+np.einsum('si,sij->sj',br,(now-world[0])[tri[ix]])
    change=np.linalg.norm(proposed-ori,axis=1)/scale
    assert np.isfinite(proposed).all() and fixed.any()
    enforced=proposed.copy()
    enforced[fixed]=ori[fixed]
    bones={key:posed_bone(Path('/tmp/edge-atlas')/file,frame,scale)
           for key,file,frame in [('clavicle','FMA13322.stl',orig['anchors']['b']),
                                   ('scapula','FMA13395.stl',orig['scapula'])]}
    r=dict(angle=ang,rigidSuperset=len(ori[fixed]),fixedSnapMm=np.quantile(change[fixed],[.5,.95,.99,1]).tolist(),checks={})
    for key,pts,top in [('highResolutionNative',now,tri.tolist()),('ordinaryOriginal',ori,np.asarray(faces).reshape(-1,3).tolist()),
                        ('ordinaryTransferred',proposed,np.asarray(faces).reshape(-1,3).tolist()),
                        ('ordinaryTransferredAndPinned',enforced,np.asarray(faces).reshape(-1,3).tolist())]:
        s=evaluate({'pts':pts,'faces':top},bones)
        r['checks'][key]={k:len(s[k]) for k in ('self','clavicle','scapula','degenerateFaceIds')}
    res.append(r)
    print('EDGE_BASIS '+json.dumps(r),flush=True)
(root/'volume-basis-preflight.json').write_text(json.dumps(dict(meta=meta,poses=res),indent=2)+'\n')
print('EDGE_BASIS_META '+json.dumps(meta),flush=True)
