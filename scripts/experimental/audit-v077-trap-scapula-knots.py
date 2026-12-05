"""Screen positive penetration increase against the real right scapula at four knots."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import trimesh

from actual_bone_contact import mesh_distances
from material_pose import material_to_bone

SCAPULA_SHA = "c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b"
POS_SHA = "0ed2316db1a6d7d211af6676d214650417187ece09ed0df086b65d8ce1d2675c"
GUARD = .1


def sha(data):
    return hashlib.sha256(data).hexdigest()


def run(bundle, pose_file, stl, output):
    manifest = json.loads((bundle / "manifest.json").read_text())
    motion = json.loads(pose_file.read_text())
    assert manifest["verifiedGridSha256"] == motion["gridSha256"]
    assert manifest["conditions"]["side"] == "right"
    p = manifest["files"]["positions"]
    xyz = (bundle / p["name"]).read_bytes()
    assert p["sha256"] == sha(xyz) == POS_SHA
    assert p["frames"] == 53 and p["verticesPerFrame"] == 23187
    x = np.frombuffer(xyz, dtype="<f4").reshape(53,23187,3).astype(float)
    assert sha(stl.read_bytes()) == SCAPULA_SHA
    bone = trimesh.load_mesh(stl, process=True)
    assert bone.is_watertight and bone.is_winding_consistent
    scale = motion["scale"]
    center = np.asarray(manifest["coordinates"]["worldCenter"])
    assert scale == manifest["coordinates"]["worldUnitsPerMm"]
    axes = np.array([[-1,0,0],[0,0,1],[0,1,0]])
    offset = np.asarray(motion["SC"])/scale - axes @ np.array([-14.91024,-129.66467,1341.37453])
    bone.vertices = np.asarray(bone.vertices) @ axes.T + offset - center/scale
    lo,hi = bone.bounds
    def depth(z):
        # Outside the AABB is necessarily outside the watertight mesh.
        result = np.zeros(len(z))
        idx = np.flatnonzero(((lo <= z) & (z <= hi)).all(axis=1))
        for start in range(0,len(idx),128):
            take = idx[start:start+128]
            result[take] = mesh_distances(bone,z[take])[0]
        return result
    poses = {p["elev"]:p for p in motion["poses"]}
    assert tuple(poses)==(0,3,6,9)
    R0,tr0 = material_to_bone(poses[0],"scapula",center,scale)
    base = depth(x[manifest["paths"]["outbound"][0]["frameOrdinal"]] @ R0 + tr0)
    rows=[]
    for direction in ("outbound","return"):
        for entry in manifest["paths"][direction]:
            elev=entry["degrees"]
            if elev not in poses:
                continue
            pose=poses[elev]
            assert pose["scapula"]["rest"] == motion["AC"]
            R,tr = material_to_bone(pose,"scapula",center,scale)
            values=depth(x[entry["frameOrdinal"]] @ R + tr)
            change=values-base
            row=dict(direction=direction,degrees=elev,baselineInside=int((base>0).sum()),
                baselineMaxDepthMm=float(base.max()),inside=int((values>0).sum()),
                maxIncreaseMm=float(change.max()),outsideGuard=int((change>GUARD).sum()),
                maxDepthMm=float(values.max()),worstVertex=int(change.argmax()))
            rows.append(row)
            print("V077_TRAP_SCAPULA_KNOT "+json.dumps(row),flush=True)
    assert len(rows)==8
    report=dict(method="all stored surface vertices at four angles per direction",
        positiveDepthIncreaseGuardMm=GUARD,scapulaSha256=SCAPULA_SHA,positionSha256=POS_SHA,
        baseline="outbound 0-degree stored pose",continuousContactCertified=False,
        triangleInteriorChecked=False,productAccepted=False,rows=rows,
        allSampledPosesPassed=all(r["outsideGuard"]==0 for r in rows))
    output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    if not report["allSampledPosesPassed"]:
        raise SystemExit(2)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("bundle","poses","scapula","output"):
        p.add_argument(key,type=Path)
    a=p.parse_args()
    run(a.bundle,a.poses,a.scapula,a.output)
