"""Independently recheck the archived 0–9 trajectory for the ordinary-render seam."""
import hashlib, json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from linear_volume_band import certify
import trimesh
from volumetric_preconditioner import coupled_boundary_predictor
from bounded_tet_volume import make_volume_corrector
from material_pose import boundary_targets,material_to_world

items=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
fixture=items/'pilot/reference'
c=np.load(fixture/'cage.npz',allow_pickle=False)
s=np.load(fixture/'conforming.npz',allow_pickle=False)
rest=c['nodes']; faces=c['sourceFaces']; classes=c['classes']; fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
scale=float(c['worldUnitsPerMm']); center=c['centerWorld']; n=len(c['sourcePoints'])
assert scale==.00555 and n==23187 and len(faces)==46402 and np.array_equal(rest[:n],s['points'])

# Reuse both accepted branches only where their anchors are bit-identical.
import sys
base=items/'prefix'
res=items/'resumed'
strength=items/'strength'
g1=base/'targets.json';g2=res/'targets.json'
assert sha(g1)=='996a7fd49befc25cc1d58bbc659d903d8a694e46c436c6c8293589fff5159df9'
assert sha(g2)=='578cd4bb1525831fe7e23fb134b44fc5b9d93cbca1deef1c8822bc39f5875852'
G,H=read(g1),read(g2)
strip=lambda p:{k:v for k,v in p.items() if k!='index'}
assert all(strip(p)==strip(H['poses'][4*i]) for i,p in enumerate(G['poses']))
indices=[4*i for i in range(22)]+[86,87,88,92,96]
H['poses']=[{**H['poses'][j],'index':i} for i,j in enumerate(indices)]
H['scale']=H['worldUnitsPerMm']
rigdir=items/'neutral-rig';rigdir.mkdir(exist_ok=True)
grid=rigdir/'targets.json'
grid.write_text(json.dumps(H,separators=(',',':'))+'\n')
assert sha(grid)=='e7391334849bb0d4e75a090b446920a450c8c889368a9f8b86245f8df89cce14'
if sys.argv[1:]==['--prepare']:
    sys.exit(0)
archived=H['poses']
grid=rigdir/'complete-targets.json'
complete=read(grid)
poses=complete['poses']
assert len(poses)==len(archived) and all({k:p[k] for k in q}==q for p,q in zip(poses,archived))
assert all('scapula' in p for p in poses)
report={'frameGridSha256':sha(grid)}
assert all(p['a']==poses[0]['a'] for p in poses)
def saved(folder,idx):
    path,=folder.glob(f'accepted-*-index-{idx:03}.npz')
    with np.load(path,allow_pickle=False) as z:
        assert np.array_equal(z['faces'],faces)
        return path,z['nodes'].copy()
assert np.array_equal(saved(base,21)[1],saved(res,84)[1])
assert sha(saved(res,87)[0])==read(strength/'report.json')['seedSha256']
out=items/'neutral-sweep';out.mkdir(exist_ok=True)
nextarc=items/'next-certified/9-to-10-certified.npz'
assert sha(nextarc)=='c427ee70b9c3fa0b4d68ea32f6e6a43c258b35ed19dceb1126e1b2c653a79682'
nodes=[];hashes=[]
sources=[(base,i) for i in range(22)]+[(res,86),(res,87),(strength,88),(strength,92),(strength,96)]
for i,(folder,idx) in enumerate(sources):
    fp,x=saved(folder,idx)
    expected=boundary_targets(rest,fixed,classes,poses[i],center,scale)
    np.testing.assert_allclose(x[fixed],expected,rtol=0,atol=1e-9)
    nodes.append(x);hashes.append(sha(fp))
with np.load(nextarc,allow_pickle=False) as seam:
    assert seam['angles'][0]==9 and np.array_equal(seam['faces'],faces)
    assert np.array_equal(seam['nodes'][0],nodes[-1]), '9-degree seam has changed'
meta=dict(sourceSha256=hashes,gridSha256=sha(grid),degrees=[p['elev'] for p in poses],
          productAccepted=False,segments=[])
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()
for i in range(len(nodes)-1):
    j=i+1
    a,b=poses[i],poses[j]
    x,y=nodes[i],nodes[j]
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    meta['segments'].append(row)
    print('CANONICAL_NEUTRAL_SEGMENT '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
        volumeUnresolved=J['unresolvedCount'],distinct=distinct['allNonadjacentPairsSeparatedByScreen'],
        distinctUnresolved=distinct['unresolvedCount'],shared=shared['allSharedPairsSeparatedBeyondSharedFeature'],
        sharedUnresolved=sum(g['unresolvedCount'] for g in shared['groups']))),flush=True)
    for key,file,digest in [('b','FMA13322.stl','f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'),
                            ('scapula','FMA13395.stl','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b')]:
        bonepath=Path('/tmp/upper-limb-atlas')/file
        assert sha(bonepath)==digest
        bone=trimesh.load_mesh(bonepath,process=True)
        assert bone.is_watertight and bone.is_winding_consistent
        bone.vertices=np.asarray(bone.vertices)@Q.T+offset-center/scale
        def signed(q):
            lo,hi=bone.bounds
            box=np.linalg.norm(np.maximum(np.maximum(lo-q,q-hi),0),axis=1)
            value=-box
            inside=np.flatnonzero(box==0)
            for start in range(0,len(inside),128):
                ii=inside[start:start+128]
                _,d,_=trimesh.proximity.closest_point(bone,q[ii])
                value[ii]=np.where(bone.contains(q[ii]),d,-d)
            return value
        label='clavicle' if key=='b' else 'scapula'
        boundpath=rigdir/f'rig-bound-{label}.json'
        bound=read(boundpath)
        assert bound['bone']==label and bound['gridSha256']==report['frameGridSha256']
        assert bound['quaternionAndFieldFloatingPointExact'] is False
        assert bound['poses'][str(i)]==a[key] and bound['poses'][str(j)]==b[key]
        r0,=[q for q in bound['rows'] if (q['fromIndex'],q['toIndex'])==(i,j)]
        e=float(r0['pointBoundMm'])
        assert 0<=r0['sampleMaxMm']<=e<.05
        reserve=float(np.ceil(e*1000)/1000)
        b0,b1=a[key],b[key]
        assert b0['rest']==b1['rest']
        to_mm=lambda local:(local+np.asarray(b0['rest'])-center)/scale
        result=screen_triangle_depth(rest[faces],material_to_world(x[:n],a,center,scale)[faces],
            material_to_world(y[:n],b,center,scale)[faces],b0['q'],b1['q'],b0['p'],b1['p'],scale,to_mm,
            signed,tolerance=.100-reserve,max_cells=2000000,relative_bound=True)
        result.update(rigReserveMm=reserve,rigBoundSha256=sha(boundpath),combinedCertifiedUpperMm=(result['maxCertifiedUpperIncreaseMm']+reserve if result['allTriangleDepthIntervalsWithinGuard'] else None))
        row['bones'][key]=result
        (out/'neutral-sweep.json').write_text(json.dumps(meta,indent=2)+'\n')
        print('CANONICAL_NEUTRAL_BONE '+json.dumps(dict(indices=[i,j],bone=key,**result)),flush=True)

meta['allAssignedIntervalsPassed']=all(row['volume']['allElementsWithinGuard'] and
    row['distinct']['allNonadjacentPairsSeparatedByScreen'] and row['shared']['allSharedPairsSeparatedBeyondSharedFeature']
    and len(row['bones'])==2 and all(b['allTriangleDepthIntervalsWithinGuard'] and
        b['combinedCertifiedUpperMm']<=.100 for b in row['bones'].values()) for row in meta['segments'])
if meta['allAssignedIntervalsPassed']:
    f=out/'0-to-9-certified.npz'
    np.savez_compressed(f,angles=meta['degrees'],nodes=np.stack(nodes),faces=faces)
    meta['bundleSha256']=sha(f)
(out/'neutral-sweep.json').write_text(json.dumps(meta,indent=2)+'\n')
print('CANONICAL_NEUTRAL_SUMMARY '+json.dumps({k:v for k,v in meta.items() if k!='segments'}),flush=True)
