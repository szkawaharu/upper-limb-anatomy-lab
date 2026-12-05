"""Frozen 9-degree offline stretch sensitivity, never a release gate.

Every arm restarts from the same hash-pinned accepted endpoint with unchanged
geometry, pin targets, volume limits, and sampled clavicle contact. Passing
this screen does not constitute acceptance of any movement or the product.
"""
import hashlib
import json
import os
from pathlib import Path

import numpy as np

from actual_bone_contact import ActualBoneContact, atlas_bones
from local_band_continuation import metrics, solve_band
from material_pose import boundary_targets
from surface_crossing_screen import screen
from volumetric_reference import Solid


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stretch_counts(solid, nodes, layer):
    s = np.linalg.svd(solid.edges(nodes) @ solid.inverse, compute_uv=False)
    outside = ((s < .5) | (s > 2.)).any(axis=1)
    return dict(metrics(solid, nodes), outsideStretchCount=int(outside.sum()),
                byAttachmentLayer=np.bincount(layer[outside], minlength=3).tolist())


def main():
    src = Path(os.environ["QA_INPUT"])
    bridge = Path(os.environ["QA_RESUME"])
    final = Path(os.environ["QA_FINAL"])
    out = Path(os.environ["QA_OUTPUT"])
    out.mkdir(parents=True, exist_ok=True)
    strength = float(os.environ["QA_STRETCH"])
    meta = json.loads(Path("tests/fixtures/v076-trap-upper-reference/metadata.json").read_text())
    pilot = json.loads((src / "report.json").read_text())
    prior = json.loads((bridge / "report.json").read_text())
    accepted = json.loads((final / "report.json").read_text())
    grid = bridge / "targets.json"
    assert pilot["allDiscreteMaterialGuardsPassed"]
    assert pilot["fixtureSha256"] == prior["fixtureSha256"] == accepted["fixtureSha256"] == meta["sha256"]
    assert accepted["completed"] and accepted["lastAcceptedIndex"] == 96
    assert accepted["sourceRunId"] == 46982598494 and accepted["sourceReportSha256"] == sha(bridge / "report.json")
    assert sha(grid) == prior["frameGridSha256"] == accepted["frameGridSha256"]
    pose = json.loads(grid.read_text())["poses"][96]
    assert pose["index"] == 96 and pose["elev"] == 9 and pose["plane"] == 0
    entry = accepted["rows"][-1]
    assert entry["index"] == 96 and entry["passed"]
    seed = final / entry["file"]
    assert sha(seed) == entry["sha256"] == "7b75971f97976d3f1e05708dba2cb88bfbac2f7c85cea2b8b3d7c130cef8b7f4"
    with np.load(src / "reference/cage.npz", allow_pickle=False) as c:
        rest, tets, faces, classes = (c[k] for k in ("nodes", "tets", "sourceFaces", "classes"))
        center, scale, weights, n = c["centerWorld"], float(c["worldUnitsPerMm"]), c["weights"], len(c["sourcePoints"])
    with np.load(src / "reference/conforming.npz", allow_pickle=False) as src_mesh:
        surface = {key: src_mesh[key] for key in src_mesh.files}
    assert np.array_equal(rest[:n], surface["points"])
    fixed = np.flatnonzero(classes >= 0)
    solid = Solid(rest, tets, fixed, element_weights=weights)
    with np.load(seed, allow_pickle=False) as data:
        for key, value in dict(rest=rest, tets=solid.tets, faces=faces, fixed=fixed, classes=classes, center=center).items():
            assert np.array_equal(data[key], value), key
        assert int(data["index"]) == 96
        initial = data["nodes"].copy()
    pins = boundary_targets(rest, fixed, classes, pose, center, scale)
    assert np.linalg.norm(initial[fixed] - pins, axis=1).max() < 1e-9
    coverage = json.loads(Path("scripts/experimental/contact-bone-sets.json").read_text())["models"][meta["id"]]
    cal = json.loads(Path("docs/validation/v076/source-bones/browser-numeric/rig-calibration.json").read_text())
    bones = atlas_bones(coverage, cal, center, scale)
    assert len(bones) == 1 and bones[0]["sha256"] == "f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be"
    contact = ActualBoneContact(surface, bones, center, scale)
    pinned = np.isin(solid.tets, fixed).any(axis=1)
    next_to_pin = np.zeros(len(rest), dtype=bool)
    next_to_pin[solid.tets[pinned]] = True
    layer = np.where(pinned, 0, np.where(next_to_pin[solid.tets].any(axis=1), 1, 2))
    baseline = stretch_counts(solid, initial.astype(np.float32).astype(float), layer)
    assert baseline["outsideVolumeCount"] == 0
    print("V077_FROZEN_START " + json.dumps(dict(strength=strength, baseline=baseline)), flush=True)
    nodes, solver = solve_band(solid, initial, contact=contact, target=pose, stretch_strength=strength)
    result = dict(strength=strength, seedSha256=sha(seed), frameGridSha256=sha(grid),
                  baseline=baseline, solver=solver, passedStaticScreen=False, productAccepted=False,
                  continuousMotionChecked=False, fullBoneSurfaceChecked=False)
    if solver["converged"]:
        stored = nodes.astype(np.float32).astype(float)
        candidate = stretch_counts(solid, stored, layer)
        pin_error = float(np.linalg.norm(nodes[fixed] - pins, axis=1).max())
        crossings, _ = screen(stored[:n], faces)
        depth = max(row["maxDepthIncreaseMm"] for row in contact.scan(stored, pose)[0])
        passed = bool(np.array_equal(nodes[fixed], initial[fixed]) and pin_error < 1e-9
                      and not len(crossings) and candidate["outsideVolumeCount"] == 0 and depth <= .1)
        result.update(candidate=candidate, pinErrorMm=pin_error, crossingCount=len(crossings),
                      vertexContactDepthIncreaseMm=depth, passedStaticScreen=passed)
        if passed:
            file = out / "candidate.npz"
            np.savez_compressed(file, nodes=nodes, rest=rest, tets=solid.tets, faces=faces,
                                fixed=fixed, classes=classes, center=center, index=96)
            result["candidateSha256"] = sha(file)
    (out / "report.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("V077_FROZEN_STRETCH " + json.dumps({k: v for k, v in result.items() if k != "solver"} |
          {"solverReason": solver["reason"]}), flush=True)


if __name__ == "__main__":
    main()
