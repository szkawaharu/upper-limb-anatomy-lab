"""Independent geometric acceptance for a new paired-experiment input.

This deliberately does not turn the failed historical identity check into a
pass. No equilibrium, medical, or product acceptance is inferred.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

SOURCE_SHA="1d261c2d378ca98a352dca1511bb1c2aa005a0a4309b9f9998d23d8397d80d0b"


def audit(root):
    frozen=json.loads((root/"v077-frozen-input.json").read_text())
    assert frozen["inputRecoveryRun"]==47595120823 and not frozen["historicalByteIdentity"]
    assert frozen["sameHistoricalOriginIDs"] and frozen["historicalPoseMatched"]
    hashes={k:hashlib.sha256((root/k).read_bytes()).hexdigest()
            for k in ("cage.npz","conforming.npz","targets.json","preparation.json")}
    assert hashes==frozen["candidateAndControlMustUseTheseSHA"]
    span=json.loads((root/"targets.json").read_text())
    assert span["source"]["sourceSha256"]==SOURCE_SHA
    with np.load(root/"cage.npz",allow_pickle=False) as data:
        g={k:data[k] for k in data.files}
    with np.load(root/"conforming.npz",allow_pickle=False) as data:
        s={k:data[k] for k in data.files}
    nodes,tets,w,classes=(g[x] for x in ("nodes","tets","weights","classes"))
    assert nodes.shape==(3037,3) and tets.shape==(18149,4)
    assert np.isfinite(nodes).all() and np.isfinite(w).all()
    assert tets.min()>=0 and tets.max()<len(nodes)
    z=nodes[tets]
    edge=np.swapaxes(z[:,1:]-z[:,:1],1,2)
    det=np.linalg.det(edge)
    assert (det>0).all() and (w>=0).all()
    src,src_faces,src_w=(g[x] for x in ("sourcePoints","sourceFaces","sourceWeights"))
    assert src.shape==(14841,3) and src_faces.shape==(29678,3)
    surf,faces,weights=(s[x] for x in ("points","faces","weights"))
    assert surf.shape==(38648,3) and faces.shape==(77292,3)
    assert faces.min()==0 and faces.max()<len(surf)
    assert np.isfinite(surf).all() and np.isfinite(weights).all()
    i,j=np.where(np.isin(src_w,[0,1]))[0],np.where(np.isin(weights,[0,1]))[0]
    assert len(i)==len(j)==993 and np.count_nonzero(src_w==0)==497
    # The conforming representation retains the original source vertex prefix.
    assert np.array_equal(surf[:len(src)],src) and np.array_equal(weights[:len(src)],src_w)
    b,ids=s["embeddingBarycentric"],s["embeddingVertices"]
    assert ids.shape==b.shape==(len(surf),4) and ids.min()>=0 and ids.max()<len(nodes)
    assert np.isfinite(b).all() and b.min()>=-1e-9
    assert np.max(np.abs(b.sum(axis=1)-1))<=1e-9
    err=np.linalg.norm(np.einsum("iv,ivc->ic",b,nodes[ids])-surf,axis=1).max()
    assert err<1e-7
    cls=classes[ids]
    active=b>1e-9
    assert all(np.all((cls[j]==weights[j,None])|~active[j],axis=1))
    assert not np.any(np.all((cls>=0)|~active,axis=1)&~np.isin(weights,[0,1]))
    directed=np.concatenate((faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]))
    unique,inverse,count=np.unique(np.sort(directed,axis=1),axis=0,return_inverse=True,return_counts=True)
    assert len(unique)==115938 and np.all(count==2)
    assert np.all(np.bincount(inverse,weights=np.where(directed[:,0]<directed[:,1],1,-1))==0)
    def area(points,indices):
        a,b,c=points[indices].transpose(1,0,2)
        return np.linalg.norm(np.cross(b-a,c-a),axis=1)/2
    provenance=s["sourceTriangle"]
    sa,fa=area(src,src_faces),area(surf,faces)
    assert np.all(sa>0) and np.all(fa>0)
    assert provenance.min()==0 and provenance.max()<len(src_faces)
    err_area=np.max(np.abs(np.bincount(provenance,weights=fa,minlength=len(sa))/sa-1))
    assert err_area<1e-9
    u,v,z=(src-src.mean(axis=0))[src_faces].transpose(1,0,2)
    vol=np.einsum("ij,ij->i",u,np.cross(v,z)).sum()/6
    prep=json.loads((root/"preparation.json").read_text())
    assert prep["fixedFacetsExact"] and prep["parentCellDensityPreserved"]
    volume_gap=abs(prep["materialQuadrature"]["sourceVolumeMm3"]/vol-1)
    weight_gap=abs(float(w.sum())-1)
    assert vol>0 and volume_gap<1e-9 and weight_gap<1e-12
    return dict(pairedInputsSha256=hashes,historicalIdentity=False,originVertices=497,
        fixedVertices=len(j),positiveCells=len(det),minimumTetVolumeMm3=float(det.min()/6),
        maxEmbeddingErrorMm=float(err),maxSourceAreaRelativeError=float(err_area),
        materialSourceVolumeRelativeError=volume_gap,normalizedIntegrationWeightError=weight_gap,experimentalControlAndCandidateInput=True,
        solved=False,productAccepted=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    data=audit(a.root)
    a.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    print("V077_DELTOID_GEOMETRIC_INPUT "+json.dumps(data),flush=True)
