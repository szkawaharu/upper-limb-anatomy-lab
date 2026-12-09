"""Anisotropy diagnostic for the 15-degree candidate; never changes its mesh."""
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from volumetric_reference import Solid
import trap15_audit_inputs as checked

root=Path('test-results/trap15-stretch')
up,_=checked.entries(root/'anchor',root/'forward')
down,_=checked.return15_to14(root/'forward',root/'reverse')
selected={'outward13':up[0],'outward15':up[-1],'independent13':down[-1]}
geom=None
for label,(folder,row) in selected.items():
    f=folder/row['file']
    assert f.parent==folder and checked.sha(f)==row['sha256']
    with np.load(f,allow_pickle=False) as a:
        assert int(a['index'])==row['index']
        if geom is None:
            geom={k:a[k].copy() for k in ('rest','tets','faces','fixed')}
            rest,tets,faces,fixed=(geom[k] for k in ('rest','tets','faces','fixed'))
            solid=Solid(rest,tets,fixed)
            m=solid.edges(rest)
            I=m@solid.inverse
            assert np.max(np.abs(I-np.eye(3)))<1e-8
            actual_surface=set(map(tuple,np.sort(faces,axis=1)))
            face_rows=tets[:,np.asarray(list(combinations(range(4),3)))]
            face_keys=np.sort(face_rows,axis=2).reshape(-1,3)
            is_boundary=np.fromiter((tuple(f) in actual_surface for f in face_keys),bool).reshape(-1,4)
            require=np.flatnonzero(is_boundary.any(axis=1))
            P=rest[face_rows[require]]
            normals=np.cross(P[:,:,1]-P[:,:,0],P[:,:,2]-P[:,:,0])
            area2=np.linalg.norm(normals,axis=2)
            winner=np.argmax(np.where(is_boundary[require],area2,-1),axis=1)
            ids=np.arange(len(require))
            area=area2[ids,winner]
            assert np.all(area>0)
            n=normals[ids,winner]/area[:,None]
            e=P[ids,winner,1]-P[ids,winner,0]
            t=e/np.linalg.norm(e,axis=1,keepdims=True)
            B=np.stack((t,np.cross(n,t)),axis=2)
            np.testing.assert_allclose(np.linalg.svd(I[require]@B,compute_uv=False),1,rtol=0,atol=1e-8)
            altitude=np.abs(np.linalg.det(m[require]))/area
            edge=P[ids,winner]
            longest=np.linalg.norm(edge-edge[:,[1,2,0]],axis=2).max(axis=1)
            aspect=altitude/longest
        assert all(np.array_equal(a[k],v) for k,v in geom.items())
        F=solid.edges(a['nodes'].astype(np.float32).astype(float))@solid.inverse
    _,sv,vt=np.linalg.svd(F)
    bad=((sv<.5)|(sv>2)).any(axis=1)
    assert int(bad.sum())==row['storedStretchCount']
    bad_surface=bad[require]
    s2=np.linalg.svd(F[require]@B,compute_uv=False)
    v=np.log(sv)
    d=np.abs(v-np.clip(v,np.log(.5),np.log(2.)))
    worst=np.argmax(d[require],axis=1)
    dot=np.abs(np.sum(vt[require,worst]*n,axis=1))
    shear=np.sum((F[require]@B)*(F[require]@n[:,:,None]),axis=1)
    def quant(x):return [float(i) for i in np.quantile(x,[0,.1,.5,.9,1])] if x.size else None
    result=dict(label=label,angle=row['elev'],snapshotSha256=row['sha256'],
        volumeOutliers=int(bad.sum()),exactBoundaryFaceOutliers=int(bad_surface.sum()),
        noExactBoundaryFaceOutliers=int(bad.sum()-bad_surface.sum()),
        tangentialOutlierFacesOfVolumeOutliers=int((bad_surface&((s2<.5)|(s2>2)).any(axis=1)).sum()),
        normalDominantAbsCosAtLeast08=int((bad_surface&(dot>=.8)).sum()),
        absNormalAlignmentOutlierQuantiles=quant(dot[bad_surface]),
        maxShearOutlierQuantiles=quant(np.abs(shear[bad_surface]).max(axis=1)),
        restAltitudeToLongestOutlierQuantiles=quant(aspect[bad_surface]),
        restAltitudeToLongestInBandBoundaryQuantiles=quant(aspect[~bad_surface]))
    if label=='outward13': results=[]
    results.append(result)
q=dict(diagnosticOnly=True,productAccepted=False,interpretation='quantiles are min,p10,median,p90,max; no change to acceptance',rows=results)
Path('test-results/trap15-stretch-normal.json').write_text(json.dumps(q,indent=2,allow_nan=False)+'\n')
print('V077_TRAP15_STRETCH_NORMAL '+json.dumps(q,allow_nan=False),flush=True)
