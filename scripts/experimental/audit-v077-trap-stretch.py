"""Read-only principal stretch diagnostic of the saved v0.77 trapezius path.

Samples the stored float32 geometry at knots and interval quarters. This
does not certify continuous stretch, physiological limits, or the product.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

SOURCE_RUNS = (46905676608, 46982598494, 47138184333, 47202995178)
INDICES = tuple(range(0, 85, 4)) + (86, 87, 88, 92, 96)
STEP_DEG = 0.09375
REFERENCE_BAND = (0.5, 2.0)
GEOMETRY_KEYS = ("rest", "tets", "fixed", "faces", "center", "classes")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def edges(nodes, tets):
    points = nodes[tets]
    return (points[:, 1:] - points[:, :1]).swapaxes(1, 2)


def measure(f, fixed_counts):
    j = np.linalg.det(f)
    require(bool(np.isfinite(j).all() and (j > 0).all()), "nonpositive/nonfinite determinant")
    stretch = np.linalg.svd(f, compute_uv=False)
    condition = stretch[:, 0] / stretch[:, -1]
    lo, hi = REFERENCE_BAND
    outside = (stretch[:, -1] < lo) | (stretch[:, 0] > hi)
    fixed_hist = np.bincount(fixed_counts[outside], minlength=5)
    a, b, c = map(int, (stretch[:, -1].argmin(), stretch[:, 0].argmax(), condition.argmax()))
    return {
        "jacobianRange": [float(j.min()), float(j.max())],
        "outsideVolumeCount": int(np.count_nonzero((j < 0.95) | (j > 1.05))),
        "minPrincipalStretch": float(stretch[a, -1]), "minStretchCell": a,
        "maxPrincipalStretch": float(stretch[b, 0]), "maxStretchCell": b,
        "maxConditionF": float(condition[c]), "maxConditionCell": c,
        "outsideStretchCount": int(outside.sum()),
        "outsideByFixedVertices": fixed_hist.tolist(),
    }, outside


def audit(dirs):
    report_paths = [d / "report.json" for d in dirs]
    digests = [digest(p) for p in report_paths]
    prefix, bridge, final, reverse = (json.loads(p.read_text()) for p in report_paths)
    require(
        bridge["resumeSourceReportSHA256"] == digests[0]
        and final["sourceReportSha256"] == digests[1]
        and reverse["sourceReportSha256"] == digests[2],
        "report provenance mismatch",
    )
    require(
        final["completed"] and reverse["completed"] and reverse["independentReverseSolve"]
        and reverse["neutralReturnPassed"]
        and bridge["frameGridSha256"] == final["frameGridSha256"] == reverse["frameGridSha256"]
        == digest(dirs[1] / "targets.json"),
        "path status or frame grid mismatch",
    )

    geometry = None

    def get_frames(folder, rows, multiplier):
        nonlocal geometry
        frames = {}
        for entry in rows:
            require(Path(entry["file"]).name == entry["file"], "invalid snapshot filename")
            snapshot = folder / entry["file"]
            require(digest(snapshot) == entry["sha256"], f"snapshot hash mismatch: {snapshot.name}")
            with np.load(snapshot, allow_pickle=False) as data:
                idx = int(data["index"])
                require(idx == entry["index"], f"snapshot index mismatch: {snapshot.name}")
                if geometry is None:
                    geometry = {key: data[key] for key in GEOMETRY_KEYS}
                else:
                    require(all(np.array_equal(data[k], geometry[k]) for k in GEOMETRY_KEYS),
                            f"snapshot geometry mismatch: {snapshot.name}")
                idx *= multiplier
                require(idx not in frames, f"duplicate snapshot index {idx}")
                frames[idx] = data["nodes"].astype(np.float32).astype(np.float64)
        return frames

    forward = {}
    for folder, rows, multiplier in zip(
        dirs, ([dict(prefix["initial"], index=0)] + prefix["rows"], bridge["rows"], final["rows"]),
        (4, 1, 1),
    ):
        fs = get_frames(folder, rows, multiplier)
        require(not forward.keys() & fs.keys(), "duplicate forward pose")
        forward.update(fs)
    require(tuple(forward) == INDICES, "incomplete forward path")
    back = get_frames(dirs[3], reverse["rows"], 1)
    require(reverse["seedSha256"] == final["rows"][-1]["sha256"], "reverse seed mismatch")
    require(tuple(back) == INDICES[-2::-1], "incomplete or out-of-order reverse path")
    back = {96: forward[96], **back}
    tets, rest = geometry["tets"], geometry["rest"]
    inv = np.linalg.inv(edges(rest, tets))
    fixed_counts = np.isin(tets, geometry["fixed"]).sum(axis=1)
    # Classify by mesh connectivity, not by an anatomical-distance claim.
    # "one edge" means a vertex shares a tetrahedron with a pinned vertex.
    vertex_next_to_pin = np.zeros(len(rest), dtype=bool)
    vertex_next_to_pin[tets[fixed_counts > 0]] = True
    adjacent = vertex_next_to_pin[tets].any(axis=1)
    layers = np.where(fixed_counts > 0, 0, np.where(adjacent, 1, 2))
    layer_names = ("sharesPinnedVertex", "oneMeshEdgeFromPin", "other")
    baseline_counts = np.bincount(layers, minlength=3)
    rest_volume = np.abs(np.linalg.det(edges(rest, tets))) / 6
    stages = {}
    critical = set()
    for direction, frames in (("forward", forward), ("reverse", back)):
        grads = {i: edges(x, tets) @ inv for i, x in frames.items()}
        knots = []
        between = []

        def sample(f, **location):
            row, outside = measure(f, fixed_counts)
            critical.update(np.flatnonzero(outside).tolist())
            row["outsideByAttachmentLayer"] = np.bincount(layers[outside], minlength=3).tolist()
            row["outlierRestVolumeFraction"] = float(rest_volume[outside].sum() / rest_volume.sum())
            return {**location, **row}

        for i, grad in grads.items():
            knots.append(sample(grad, index=i, deg=i * STEP_DEG))
        for i, k in zip(grads, list(grads)[1:]):
            for t in (0.25, 0.5, 0.75):
                between.append(sample((1 - t)*grads[i] + t*grads[k], fromIndex=i, toIndex=k,
                                      t=t, deg=((1 - t)*i + t*k)*STEP_DEG))
        stages[direction] = {"knots": knots, "quarterSamples": between}
    critical_ids = np.array(sorted(critical), dtype=int)
    critical_counts = np.bincount(layers[critical_ids], minlength=3)
    localization = [
        {"layer": name, "meshCells": int(pop),
         "everOutsideCells": int(n),
         "everOutsideFractionWithinLayer": float(n / pop) if pop else None}
        for name, pop, n in zip(layer_names, baseline_counts, critical_counts)
    ]
    return {
        "attachmentLocalization": localization,
        "sourceRuns": SOURCE_RUNS, "sourceReportSha256": digests,
        "frameGridSha256": reverse["frameGridSha256"], "tetrahedra": len(tets),
        "stretchDiagnosticBand": REFERENCE_BAND, "continuousStretchCertified": False,
        "productAccepted": False, "stages": stages,
        "stretchOutlierCellIds": sorted(critical),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("prefix", "bridge", "final", "reverse", "output"):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    report = audit([args.prefix, args.bridge, args.final, args.reverse])
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print("V077_STRETCH_LOCALIZATION " + json.dumps(report["attachmentLocalization"]), flush=True)


if __name__ == "__main__":
    main()
