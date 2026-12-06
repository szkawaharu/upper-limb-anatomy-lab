"""Screen sampled geometry from the browser-only trapezius edge trial."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import trimesh

from actual_bone_contact import mesh_distances
from material_pose import rigid

FILES = {
    "clavicle": ("FMA13322.stl", "f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be"),
    "scapula": ("FMA13395.stl", "c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b"),
}
AXES = np.array([[-1, 0, 0], [0, 0, 1], [0, 1, 0]])
GUARD = 0.1


def depth(mesh, points):
    lo, hi = mesh.bounds
    result = np.zeros(len(points))
    inds = np.flatnonzero(((lo <= points) & (points <= hi)).all(axis=1))
    for k in range(0, len(inds), 96):
        ids = inds[k:k + 96]
        result[ids] = mesh_distances(mesh, points[ids])[0]
    return result


def main(root):
    raw = (root / "edge-contact-input.json").read_bytes()
    source = json.loads(raw)
    assert source["schema"] == "v077/edge-contact-input/1"
    samples = source["samples"]
    assert [p["angle"] for p in samples] == [0, 9, 10, 11, 30]
    assert [p["drawn"] for p in samples] == [False, False, True, True, True]
    assert [p["qualified"] for p in samples] == [True, True, False, False, False]
    scale = samples[0]["scale"]
    origin = np.asarray(samples[0]["atlasOrigin"])
    cal = json.loads(Path("docs/validation/v076/source-bones/browser-numeric/rig-calibration.json").read_text())
    assert scale == cal["scale"] == .00555
    np.testing.assert_allclose(origin + scale * (AXES @ [-14.91024, -129.66467, 1341.37453]),
                               cal["landmarks"]["SC"], rtol=0, atol=1e-9)
    faces = np.asarray(samples[0]["faces"], dtype=np.int64).reshape(-1, 3)
    assert faces.shape == (27213, 3) and faces.min() >= 0 and faces.max() < 13455
    fixed = np.asarray(samples[0]["fixed"], dtype=np.int64)
    assert len(fixed) == len(np.unique(fixed)) == 5258
    rows = []
    for name, (filename, sha) in FILES.items():
        stl = root / filename
        assert hashlib.sha256(stl.read_bytes()).hexdigest() == sha
        mesh = trimesh.load_mesh(stl, process=True)
        assert mesh.is_watertight and mesh.is_winding_consistent
        mesh.vertices = np.asarray(mesh.vertices) @ AXES.T + origin / scale
        baseline = None
        for sample in samples:
            assert sample["scale"] == scale and np.array_equal(sample["atlasOrigin"], origin)
            x = np.asarray(sample["positions"], dtype=np.float64).reshape(-1, 3)
            assert x.shape == (13455, 3) and np.isfinite(x).all()
            frame = sample["bones"][name]
            assert abs(np.linalg.norm(frame["q"]) - 1) < 1e-8
            R, t = rigid(frame)
            v = (x - t) @ R / scale
            d = depth(mesh, np.concatenate([v, v[faces].mean(axis=1)]))
            if baseline is None:
                baseline = d
            inc = d - baseline
            row = dict(bone=name, angle=sample["angle"], maxBaselineDepthMm=float(baseline.max()),
                       maxDepthMm=float(d.max()), maxVertexIncreaseMm=float(inc[:len(v)].max()),
                       maxCentroidIncreaseMm=float(inc[len(v):].max()),
                       vertexViolations=int((inc[:len(v)] > GUARD).sum()),
                       centroidViolations=int((inc[len(v):] > GUARD).sum()),
                       fixedVertexViolations=int((inc[fixed] > GUARD).sum()))
            rows.append(row)
            print("V077_TRAP_EDGE_CONTACT " + json.dumps(row), flush=True)
    passed = all(r["vertexViolations"] == r["centroidViolations"] == 0 for r in rows)
    result = dict(inputSha256=hashlib.sha256(raw).hexdigest(), poses=[0,9,10,11,30],
                  method="all surface vertices and triangle centroids vs corresponding 0-degree samples",
                  sampledPassed=passed, positiveDepthIncreaseGuardMm=GUARD,
                  continuousCertified=False, productAccepted=False, rows=rows)
    (root / "edge-contact-report.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return passed


if __name__ == "__main__":
    sys.exit(0 if main(Path(sys.argv[1])) else 2)
