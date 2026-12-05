"""Pack the approved stored trapezius surface for an isolated research preview."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

INDICES = [*range(0, 85, 4), 86, 87, 88, 92, 96]
STEP = .09375
GRID_SHA = "578cd4bb1525831fe7e23fb134b44fc5b9d93cbca1deef1c8822bc39f5875852"
SOURCES = [46905676608, 46982598494, 47505719050, 47509527583, 47518961327]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def run(root, out):
    folders = [root / name for name in ("prefix", "bridge", "outbound", "short", "return")]
    raw = [(d / "report.json").read_bytes() for d in folders]
    p, b, f, s, n = map(json.loads, raw)
    digests = list(map(sha, raw))
    assert b["resumeSourceReportSHA256"] == digests[0]
    assert f["sourceReportSha256"] == digests[1]
    assert s["sourceReportSha256"] == n["sourceReportSha256"] == digests[2]
    assert n["resumeReportSha256"] == digests[3]
    assert b["rows"][-1]["sha256"] == f["seedSha256"]
    assert f["rows"][-1]["sha256"] == s["seedSha256"] == n["forwardEndpointSha256"]
    assert s["rows"][-1]["sha256"] == n["seedSha256"]
    assert f["completed"] and s["requestedSegmentCompleted"] and n["completed"]
    assert s["independentReverseSolve"] and n["independentReverseSolve"] and n["neutralReturnPassed"]
    grid_bytes = (folders[1] / "targets.json").read_bytes()
    assert sha(grid_bytes) == b["frameGridSha256"] == f["frameGridSha256"] == s["frameGridSha256"] == n["frameGridSha256"] == GRID_SHA
    grid = json.loads(grid_bytes)
    assert grid["stepDeg"] == STEP and len(grid["poses"]) == 97
    assert grid["neck"] == grid["axial"] == 0
    surface = {}
    geom = None
    keys = ("rest", "tets", "fixed", "faces", "center", "classes")
    def frame(group, entry, i):
        nonlocal geom
        name = entry["file"]
        assert Path(name).name == name
        source = (folders[group] / name).read_bytes()
        assert sha(source) == entry["sha256"]
        import io
        with np.load(io.BytesIO(source), allow_pickle=False) as a:
            assert int(a["index"]) == entry["index"]
            assert i == entry["index"] * (4 if group == 0 else 1)
            if geom is None:
                geom = {key: a[key].copy() for key in keys}
                faces = geom["faces"]
                assert faces.shape == (46402,3) and faces.min() == 0
                assert len(geom["tets"]) == 80265
            assert all(np.array_equal(a[key], geom[key]) for key in keys)
            count = int(geom["faces"].max())+1
            nodes = a["nodes"][:count].astype("<f4")
            assert nodes.shape == (count,3) and np.isfinite(nodes).all()
        key = (group, i)
        assert key not in surface
        surface[key] = nodes
        return {"index": i, "degrees": i*STEP, "sourceSnapshotSha256": entry["sha256"]}
    def rows(group, entries, scale=1):
        assert all(e["passed"] for e in entries)
        return [frame(group,e,e["index"]*scale) for e in entries]
    up = [(0,frame(0,dict(p["initial"],index=0),0))]
    up += [(0,r) for r in rows(0,p["rows"],4)]
    up += [(1,r) for r in rows(1,b["rows"])]
    up += [(2,r) for r in rows(2,f["rows"])]
    down = [up[-1]]+[(3,r) for r in rows(3,s["rows"])]+[(4,r) for r in rows(4,n["rows"])]
    assert [r["index"] for _,r in up] == INDICES
    assert [r["index"] for _,r in down] == INDICES[::-1]
    order = list(surface)
    ids = {key:i for i,key in enumerate(order)}
    assert len(order) == 53
    blob = b"".join(surface[key].tobytes(order="C") for key in order)
    faces = geom["faces"].astype("<u4")
    topology = faces.tobytes(order="C")
    stride = surface[order[0]].nbytes
    assert len(blob) == 53*stride
    assert len(topology) == 46402*3*4
    # Verify packed byte order and frame addressing, not just file lengths.
    for i,key in enumerate(order):
        packed = np.frombuffer(blob, dtype="<f4", count=stride//4, offset=i*stride).reshape(-1,3)
        assert np.array_equal(packed,surface[key])
    assert np.array_equal(np.frombuffer(topology,dtype="<u4").reshape(-1,3),geom["faces"])
    audit_ids = {"outboundClavicle":47544544284,"returnClavicle":47532395139}
    manifest = {
        "schema":"upper-limb-lab/trap-preview/1","experimental":True,
        "productAccepted":False,"conditions":{"elevationDegrees":[0,9],"planeDegrees":0,
          "axialDegrees":0,"neckDegrees":0,"isolatedMuscle":"upper-trapezius","side":"right"},
        "coordinates":{"positions":"source-relative millimeters","worldUnitsPerMm":grid["worldUnitsPerMm"],
          "worldCenter":geom["center"].tolist(),"renderInterpolation":"piecewise linear, direction-specific"},
        "files":{"positions":{"name":"positions.f32le","sha256":sha(blob),"frames":53,
          "verticesPerFrame":stride//12,"frameBytes":stride},
          "triangles":{"name":"triangles.u32le","sha256":sha(topology),"triangles":len(faces)}},
        "verifiedGridSha256":GRID_SHA,"sourceRunIds":SOURCES,"sourceReportSha256":digests,"numericAuditRunIds":audit_ids,
        "paths":{name:[dict(r,frameOrdinal=ids[group,r["index"]]) for group,r in path]
                 for name,path in (("outbound",up),("return",down))}}
    out.mkdir(parents=True,exist_ok=True)
    for name,data in (("positions.f32le",blob),("triangles.u32le",topology)):
        file=out/name
        file.write_bytes(data)
        assert sha(file.read_bytes()) == sha(data)
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")
    print("V077_TRAP_PREVIEW "+json.dumps(dict(frames=len(order),bytes=len(blob),
          vertices=stride//12,triangles=len(faces),sha256=sha(blob))),flush=True)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    run(args.source,args.output)
