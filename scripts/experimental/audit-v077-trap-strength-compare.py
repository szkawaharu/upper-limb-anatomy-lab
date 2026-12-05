"""Compare sampled stretch at matching angles without running a solver."""
import json
from pathlib import Path
import runpy
import sys

import numpy as np

base = runpy.run_path(str(Path(__file__).with_name("audit-v077-trap-stretch.py")))
require, digest, edges, measure = (base[k] for k in ("require", "digest", "edges", "measure"))
indices, step, keys = (base[k] for k in ("INDICES", "STEP_DEG", "GEOMETRY_KEYS"))


def main(root):
    legacy = json.loads((root / "trap-stretch.json").read_text())
    folders = [root / x for x in ("trap-resumed", "trap-strong-forward",
                                  "trap-strong-short", "trap-strong-neutral")]
    files = [d / "report.json" for d in folders]
    b, f, s, n = [json.loads(p.read_text()) for p in files]
    h = [digest(p) for p in files]
    require(legacy["sourceReportSha256"][1] == h[0] == f["sourceReportSha256"]
            and h[1] == s["sourceReportSha256"] == n["sourceReportSha256"]
            and h[2] == n["resumeReportSha256"], "report chain mismatch")
    require(legacy["frameGridSha256"] == digest(folders[0] / "targets.json")
            == b["frameGridSha256"] == f["frameGridSha256"] == s["frameGridSha256"]
            == n["frameGridSha256"], "pose grid mismatch")
    require(f["completed"] and s["requestedSegmentCompleted"] and n["completed"]
            and n["neutralReturnPassed"] and s["independentReverseSolve"]
            and n["independentReverseSolve"]
            and f["stretchStrength"] == s["stretchStrength"] == n["stretchStrength"] == 1000,
            "candidate path qualification mismatch")
    require(b["rows"][-1]["sha256"] == f["seedSha256"]
            and f["rows"][-1]["sha256"] == s["seedSha256"] == n["forwardEndpointSha256"]
            and s["rows"][-1]["sha256"] == n["seedSha256"], "join hash mismatch")
    geom = None

    def read(folder, row):
        nonlocal geom
        p = Path(row["file"])
        require(p.name == row["file"], "invalid snapshot path")
        snap = folder / p
        require(digest(snap) == row["sha256"], f"snapshot hash mismatch: {p}")
        with np.load(snap, allow_pickle=False) as data:
            require(int(data["index"]) == row["index"], f"index mismatch: {p}")
            if geom is None:
                geom = {k: data[k] for k in keys}
            require(all(np.array_equal(data[k], geom[k]) for k in keys),
                    f"geometry mismatch: {p}")
            return data["nodes"].astype(np.float32).astype(float)

    join = read(folders[0], b["rows"][-1])
    tets, rest = geom["tets"], geom["rest"]
    require(len(tets) == legacy["tetrahedra"], "cell count mismatch")
    inv = np.linalg.inv(edges(rest, tets))
    fixed = np.isin(tets, geom["fixed"]).sum(axis=1)

    def chain(report, folder, order):
        rows = report["rows"]
        require([(row["fromIndex"], row["index"]) for row in rows] ==
                list(zip(order, order[1:])) and all(row["passed"] for row in rows),
                "unexpected interval coverage or failed solver gate")
        return {row["index"]: read(folder, row) for row in rows}

    tail = indices[indices.index(87):]
    forward = {87: join, **chain(f, folders[1], tail)}
    back = {96: forward[96],
            **chain(s, folders[2], tail[::-1]),
            **chain(n, folders[3], indices[:indices.index(87)+1][::-1])}
    result = {}
    for direction, frames in (("forward", forward), ("reverse", back)):
        stage = legacy["stages"][direction]
        old_knots = {r["index"]: r for r in stage["knots"]}
        old_quarters = {(r["fromIndex"], r["toIndex"], r["t"]): r
                        for r in stage["quarterSamples"]}
        grads = {i: edges(x, tets) @ inv for i, x in frames.items()}

        def compare(g, old, **location):
            m, _ = measure(g, fixed)
            cols = ("outsideStretchCount", "minPrincipalStretch", "maxPrincipalStretch",
                    "outsideVolumeCount")
            return {**location, "deg": old["deg"],
                    "baseline": {k: old[k] for k in cols}, "candidate": {k: m[k] for k in cols},
                    "outsideDelta": m["outsideStretchCount"] - old["outsideStretchCount"]}

        rows = [compare(g, old_knots[i], index=i) for i, g in grads.items()]
        for i, j in zip(grads, list(grads)[1:]):
            for t in (0.25, 0.5, 0.75):
                rows.append(compare((1-t)*grads[i]+t*grads[j], old_quarters[i,j,t],
                                    fromIndex=i, toIndex=j, t=t))
        require(len(rows) == (13 if direction == "forward" else 105), "sample count mismatch")
        result[direction] = rows
        out = dict(samples=len(rows),
                   improved=sum(r["outsideDelta"] < 0 for r in rows),
                   worsened=sum(r["outsideDelta"] > 0 for r in rows),
                   unchanged=sum(r["outsideDelta"] == 0 for r in rows),
                   peakBaseline=max(r["baseline"]["outsideStretchCount"] for r in rows),
                   peakCandidate=max(r["candidate"]["outsideStretchCount"] for r in rows),
                   largestIncrease=max(rows, key=lambda r: r["outsideDelta"]),
                   join=next(r for r in rows if r.get("index") == 87))
        print("V077_STRETCH_COMPARE " + json.dumps(dict(direction=direction, **out)), flush=True)
    (root / "trap-stretch-compare.json").write_text(json.dumps(dict(
        baselineRuns=legacy["sourceRuns"], candidateRuns=[46982598494,47505719050,47509527583,47518961327],
        candidateReportSha256=h, baselineReportSha256=legacy["sourceReportSha256"],
        stretchDiagnosticBand=base["REFERENCE_BAND"], continuousStretchCertified=False,
        comparisonIsolatedStrengthEffect=False, productAccepted=False, stages=result),
        indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
