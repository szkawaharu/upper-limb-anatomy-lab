"""Construct diagnostic conforming cages directly at the pinned 45-degree shape."""
import hashlib,json
from pathlib import Path
import numpy as np
import tetgen
from material_pose import boundary_targets
from volumetric_reference import Solid
from linear_swept_separation import screen_linear_motion

r=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
out=r/'posed-cage';out.mkdir()
fixture=r/'pilot/reference'
c=np.load(fixture/'cage.npz',allow_pickle=False)
rest=c['nodes']; faces=c['sourceFaces']; classes=c['classes']; fixed=np.flatnonzero(classes>=0)
scale=float(c['worldUnitsPerMm']); center=c['centerWorld']; n=len(c['sourcePoints'])
assert scale==.00555 and n==23187 and len(faces)==46402
assert np.all(fixed<n) and np.array_equal(np.unique(faces),np.arange(n))
old=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
p=r/'previous'/'45-56-isochoric-strain.npz'
origin=read(p.parent/'wide-study.json')
g=r/'wide-rig'/'targets.json'
assert sha(p)==origin['sha256'] and sha(g)==origin['gridSha256']=='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
with np.load(p,allow_pickle=False) as d:
    assert d['angles'][0]==45 and np.array_equal(d['faces'],faces)
    base=d['nodes'][0].astype('f8')
relief=r/'relief'/'45-50-shoulder-relief-path.npz'
assert sha(relief)=='41da07ead41e19be9ea805558d313d14ab93f2dae4a1eaeb3a2ab8fc3a2fe2a3'
with np.load(relief,allow_pickle=False) as other:
    assert other['angles'][0]==45 and np.array_equal(base.astype('f4'),other['nodes'][0].astype('f4'))
pose=read(g)['poses'][0]
assert pose['elev']==45
pins=boundary_targets(rest,fixed,classes,pose,center,scale)
assert np.linalg.norm(base[fixed]-pins,axis=1).max()<1e-8
old_edges=old.edges(base)
oldJ=np.linalg.det(old_edges@old.inverse)
assert len(oldJ)>0 and oldJ.min()>0
skin=np.ascontiguousarray(base[:n])
unresolved=screen_linear_motion(skin,skin,faces,max_depth=0)['unresolvedCount']
assert unresolved==0
new_classes=lambda x:np.r_[classes[:n],np.full(len(x)-n,-1)]
faces_key=np.unique(np.sort(faces,axis=1),axis=0)
def get_edges(x,t):
    v=x[t]
    return (v[:,1:]-v[:,:1]).transpose(0,2,1)
def compare(x,t):
    vol=np.abs(np.linalg.det(get_edges(x,t)))/6
    bad=np.linalg.cond(get_edges(x,t))
    return dict(nodes=len(x),elements=len(t),interiorNodes=len(x)-n,
        withMovableInterior=int(np.any(t>=n,axis=1).sum()),
        conditionPercentiles=np.quantile(bad,[.5,.9,.95,.99,1.]).tolist(),
        tetVolumeSumMm3=float(vol.sum()),
        smallestVolumeMm3=float(vol.min()))
def boundary(t):
    allfaces=np.concatenate([np.sort(np.delete(t,i,axis=1),axis=1) for i in range(4)])
    f,c=np.unique(allfaces,axis=0,return_counts=True)
    assert c.max()<=2
    return f[c==1]
old_base=compare(base,old.tets)
meta=dict(oldBase=old_base,pinnedSourceSha256=sha(p),calibratedRigSha256=sha(g),
    exactPinCount=len(fixed),staticSkinUnresolved=unresolved,variants=[],
    restMaterialTransferCertified=False,motionCertified=False,releaseEligible=False)
dest=out/'posed-cage.json'
dest.write_text(json.dumps(meta,indent=2)+'\n')
for name,opts in [('quality',dict(quality=True,minratio=2.,steinerleft=12000)),
                  ('cdt',dict(quality=False,cdt=True,steinerleft=0))]:
    rec=dict(name=name);meta['variants'].append(rec)
    try:
        mesh=tetgen.TetGen(skin,faces.astype('i4'))
        x,t,*_=mesh.tetrahedralize(plc=True,nobisect=True,nomergefacet=True,nomergevertex=True,
                                  nojettison=True,docheck=True,quiet=True,**opts)
        assert len(x)>=n and np.array_equal(x[:n],skin),'original coordinates or IDs changed'
        assert np.array_equal(boundary(t),faces_key),'boundary triangles changed'
        keep=np.unique(t)
        assert np.array_equal(keep[:n],np.arange(n)),'unused source boundary vertex'
        unused=len(x)-len(keep)
        if unused:
            renumber=np.full(len(x),-1,dtype=np.int64)
            renumber[keep]=np.arange(len(keep))
            x,t=x[keep].copy(),renumber[t]
        assert np.array_equal(x[:n],skin) and np.array_equal(boundary(t),faces_key)
        rec['removedUnusedInteriorNodes']=unused
        grid=get_edges(x,t)
        det=np.linalg.det(grid)
        assert np.min(np.abs(det))>0 and np.isfinite(det).all(),'singular tet'
        flipped=det<0
        t=t.copy()
        t[flipped,2],t[flipped,3]=t[flipped,3].copy(),t[flipped,2].copy()
        assert np.all(np.linalg.det(get_edges(x,t))>0)
        assert np.array_equal(x[fixed],base[fixed])
        info=compare(x,t)
        assert abs(info['tetVolumeSumMm3']/old_base['tetVolumeSumMm3']-1)<1e-8,'mesh does not fill the same material domain'
        assert info['withMovableInterior']>0,'no interior degrees of freedom'
        pack=out/(name+'-45.npz')
        np.savez_compressed(pack,nodes=x,tets=t,faces=faces,classes=new_classes(x),
            old45=base,oldTets=old.tets,oldRestVolume=old.volumes,oldJ45=oldJ)
        rec.update(acceptedForTransferStudy=True,metrics=info,archiveSha256=sha(pack))
    except (RuntimeError,ValueError,AssertionError) as err:
        rec.update(acceptedForTransferStudy=False,error=str(err))
    print('POSED_CAGE '+json.dumps(rec,allow_nan=False),flush=True)
    dest.write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
