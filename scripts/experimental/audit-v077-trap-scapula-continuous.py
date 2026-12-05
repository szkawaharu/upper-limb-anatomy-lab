"""Audit stored muscle triangles against the normal right scapula motion envelope."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import trimesh

from continuous_bone_triangle_depth import screen_triangle_depth, synthetic
from material_pose import material_to_bone

SCAPULA_SHA="c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b"
POS_SHA="0ed2316db1a6d7d211af6676d214650417187ece09ed0df086b65d8ce1d2675c"
GRID_SHA="578cd4bb1525831fe7e23fb134b44fc5b9d93cbca1deef1c8822bc39f5875852"
KNOTS=[*range(0,85,4),86,87,88,92,96]
GUARD=.1


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(a):
    manifest=json.loads((a.bundle/"manifest.json").read_text())
    assert manifest["verifiedGridSha256"]==GRID_SHA
    assert manifest["conditions"]==dict(elevationDegrees=[0,9],planeDegrees=0,
        axialDegrees=0,neckDegrees=0,isolatedMuscle="upper-trapezius",side="right")
    p,t=manifest["files"]["positions"],manifest["files"]["triangles"]
    xyz=(a.bundle/p["name"]).read_bytes()
    triangles=(a.bundle/t["name"]).read_bytes()
    assert sha(xyz)==p["sha256"]==POS_SHA and sha(triangles)==t["sha256"]
    assert sha(a.scapula.read_bytes())==SCAPULA_SHA
    x=np.frombuffer(xyz,dtype="<f4").reshape(53,23187,3).astype(float)
    faces=np.frombuffer(triangles,dtype="<u4").reshape(46402,3)
    assert int(faces.max())<23187 and np.isfinite(x).all()
    cover=a.bounds.read_bytes()
    bounds=json.loads(cover)
    assert bounds["intervals"]==26 and bounds["atlasVertices"]==339768
    assert 177.38 < bounds["radiusMm"] < 177.39 and 149.33 < bounds["acFromScMm"] < 149.34
    ordered=list(zip(KNOTS,KNOTS[1:]))
    assert [(r["fromIndex"],r["toIndex"]) for r in bounds["rows"]]==ordered
    reserves={}
    for row in bounds["rows"]:
        pair=row["fromIndex"],row["toIndex"]
        assert 0 < row["pointBoundMm"] < .049
        # Round up per interval to keep the margin sufficient without
        # charging the worst motion discrepancy to all the quiet intervals.
        reserves[pair]=np.ceil(row["pointBoundMm"]*1000)/1000
    poses={int(k):v for k,v in bounds["poses"].items()}
    assert list(poses)==KNOTS
    cal=json.loads(Path("docs/validation/v076/contact-rms/rig-calibration.json").read_text())
    center=np.asarray(manifest["coordinates"]["worldCenter"])
    scale=manifest["coordinates"]["worldUnitsPerMm"]
    assert cal["scale"]==scale
    sc,ac=cal["landmarks"]["SC"],cal["landmarks"]["AC"]
    assert all(v["rest"]==ac for v in poses.values())
    bone=trimesh.load_mesh(a.scapula,process=True)
    assert bone.is_watertight and bone.is_winding_consistent
    axes=np.array([[-1,0,0],[0,0,1],[0,1,0]])
    offset=np.asarray(sc)/scale - axes@np.array([-14.91024,-129.66467,1341.37453])
    bone.vertices=np.asarray(bone.vertices)@axes.T+offset-center/scale
    radius=np.linalg.norm(bone.vertices-(np.asarray(ac)-center)/scale,axis=1).max()
    assert abs(radius-bounds["radiusMm"])<1e-9
    lo,hi=bone.bounds
    def signed(v):
        d=np.linalg.norm(np.maximum(np.maximum(lo-v,v-hi),0),axis=1)
        result=-d
        ids=np.flatnonzero(d==0)
        for i in range(0,len(ids),64):
            pick=ids[i:i+64]
            _,near,_=trimesh.proximity.closest_point(bone,v[pick])
            result[pick]=np.where(bone.contains(v[pick]),near,-near)
        return result
    identity=dict(q=[0,0,0,1],p=[0,0,0],rest=[0,0,0])
    forward=manifest["paths"]["outbound"]
    R0,tr0=material_to_bone(dict(a=identity,scapula=poses[0]),"scapula",center,scale)
    rest=(x[forward[0]["frameOrdinal"]] @ R0 + tr0)[faces]
    path=manifest["paths"][a.direction]
    assert [e["index"] for e in path]==(KNOTS if a.direction=="outbound" else KNOTS[::-1])
    selected=list(zip(path,path[1:]))[a.group*6:(a.group+1)*6]
    assert selected
    rows=[]
    report=dict(direction=a.direction,group=a.group,scapulaSha256=SCAPULA_SHA,
        positionSha256=POS_SHA,boundReportSha256=sha(cover),finalGuardMm=GUARD,
        muscleInterpolation="saved float32 vertices, linear between knots",
        allBonesValidated=False,productAccepted=False,rows=rows)
    synthetic()
    for e,f in selected:
        i,j=e["index"],f["index"]
        ba,bb=poses[i],poses[j]
        reserve=float(reserves[tuple(sorted((i,j)))])
        # Positive penetration is 1-Lipschitz in a fixed bone chart.
        # If either query is inside, use that motion's pivot/radius to
        # bound the two inverse-chart queries; if both outside depth is 0.
        check=screen_triangle_depth(rest,(x[e["frameOrdinal"]]*scale+center)[faces],
            (x[f["frameOrdinal"]]*scale+center)[faces],
            ba["q"],bb["q"],ba["p"],bb["p"],scale,
            lambda v:(v+np.asarray(ac)-center)/scale,signed,
            tolerance=GUARD-reserve,max_cells=8_000_000,relative_bound=True)
        row=dict(fromIndex=i,toIndex=j,reserveMm=reserve,boneDepth=check,
                 passed=check["allTriangleDepthIntervalsWithinGuard"])
        rows.append(row)
        print("V077_SCAPULA_CONTINUOUS "+json.dumps(row),flush=True)
        a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    report["allIntervalsPassed"]=all(r["passed"] for r in rows)
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    if not report["allIntervalsPassed"]: raise SystemExit(2)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for field in ("bundle","bounds","scapula","output"):
        parser.add_argument(field,type=Path)
    parser.add_argument("direction",choices=("outbound","return"))
    parser.add_argument("group",type=int,choices=range(5))
    audit(parser.parse_args())
