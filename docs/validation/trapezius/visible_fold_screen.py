#!/usr/bin/env python3
"""Compare captured left-shoulder A/B poses against a fixed-camera prominent-fold screen.

Run with Python 3 and Pillow, NumPy, and SciPy. Each directory must contain the matched WebKit
capture contract's summary.json and PNGs. Tested with the v0.76 common-renderer fixture at
plane 57°, whose exact source commit is passed on the command line. This is supplemental
visual evidence: not a general detector, geometric proof, or hardware test.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import label

CROP_X, CROP_Y = 18, 170
OFF_CONTOUR = (94, 42, 142, 79)
MUSCLE_PRESENT = (94, 91, 142, 119)
VIEWS = ("back", "rear-oblique")
TARGET = (-.4692391117148057, 1.7813624424140637, .3454601600284596)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mask(im, rect):
    x0, y0, x1, y1 = rect
    region = im[CROP_Y + y0:CROP_Y + y1, CROP_X + x0:CROP_X + x1, :3].astype(np.int16)
    r, g, b = region.transpose(2, 0, 1)
    return (r > 115) & (g > 65) & (r > g + 18) & (g * 4 > b * 5) & (r > b + 50)


def measure(path: Path) -> dict:
    with Image.open(path) as f:
        if f.size != (390, 664):
            raise ValueError(f"Expected fixed viewport 390x664: {path.name}")
        im = np.asarray(f.convert("RGB"))
    edge = mask(im, OFF_CONTOUR)
    support = mask(im, MUSCLE_PRESENT)
    lab, k = label(edge)
    largest = int(np.bincount(lab.ravel())[1:].max()) if k else 0
    return {"windowPixels": int(edge.sum()), "largestConnected": largest, "supportPixels": int(support.sum())}


def capture_path(directory: Path, row: dict) -> Path:
    item = Path(row["file"])
    if item.is_absolute() or item.name != row["file"] or item.suffix.lower() != ".png":
        raise ValueError("Only local PNG basenames are supported in a capture manifest")
    path = directory / item
    if sha256(path) != row["sha256"]:
        raise ValueError(f"Capture changed: {path.name}")
    return path


def paired_rows(directory: Path, source_commit: str):
    manifest = json.loads((directory / "summary.json").read_text(encoding="utf-8"))
    commit = manifest.get("stockCommit", manifest.get("source", {}).get("commit"))
    if commit != source_commit or manifest.get("releaseEligible") is not False:
        raise ValueError(f"Unexpected capture source or scope: {directory.name}")
    angles = sorted({row["angle"] for row in manifest["rows"]})
    for view in VIEWS:
        for angle in angles:
            # Pick the outbound pair for a reciprocal capture; confirm order and matching state.
            matches = [q for q in manifest["rows"] if q["view"] == view and q["angle"] == angle]
            if len(matches) < 2:
                raise ValueError(f"Missing A/B pair at {angle} degrees in {view}")
            a, b = matches[:2]
            if (a["mode"], b["mode"]) != ("trace-base", "trace-trial"):
                raise ValueError("Expected ordinary, trial capture order")
            if a["camera"] != b["camera"] or a["poseEvidence"] != b["poseEvidence"] or a["fields"] != b["fields"]:
                raise ValueError("A/B captures do not have the same pose and camera")
            if abs(float(a["camera"]["yaw"]) - (0.0 if view == "back" else -0.20)) > 1e-8:
                raise ValueError(f"Unexpected yaw in {view}")
            camera = a["camera"]
            if abs(float(camera["zoom"]) - 1.35) > 1e-8 or abs(float(camera["pitch"]) - 0.12) > 1e-8:
                raise ValueError("Pose is outside the fixed zoom and pitch")
            if camera["cameraAuto"] or camera["autoFit"] or not np.allclose(camera["target"], TARGET, rtol=0, atol=1e-8):
                raise ValueError("Pose is outside the fixed camera target")
            if a["fields"]["plane"] != 57:
                raise ValueError("This screen only supports the 57-degree elevation plane")
            if not all(q["trap"] and q["surface"] and q["muscles"] for q in (a, b)):
                raise ValueError("Combined stock model is not visible")
            if a["geometryDraw"] is not None or b["geometryDraw"] != {
                "elev": angle, "plane": 57, "side": "left", "other": True, "glError": 0
            }:
                raise ValueError("Expected left candidate with unchanged surrounding anatomy")
            yield {
                "view": view,
                "angle": angle,
                "before": measure(capture_path(directory, a)),
                "trial": measure(capture_path(directory, b)),
                "beforeSHA256": a["sha256"],
                "trialSHA256": b["sha256"],
            }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-commit", required=True, help="Exact commit of the ordinary capture fixture")
    p.add_argument("--calibration-dir", required=True, type=Path, help="Previously matched 38–40° capture")
    p.add_argument("--capture-dir", required=True, action="append", type=Path, help="Independent comparison, repeatable")
    a = p.parse_args()
    ref = list(paired_rows(a.calibration_dir, a.source_commit))
    if {q["angle"] for q in ref} != {38, 39, 40}:
        raise ValueError("Calibration must be pinned to 38–40°; recalibration is not automatic")
    floor = min(q["before"]["largestConnected"] for q in ref)
    ceiling = max(q["trial"]["largestConnected"] for q in ref)
    if floor <= ceiling + 8:
        raise ValueError("Calibration does not separate the known fold from the trial")
    threshold = (floor + ceiling) // 2
    min_support = min(q["trial"]["supportPixels"] for q in ref) * 0.65
    entries = []
    for d in a.capture_dir:
        for q in paired_rows(d, a.source_commit):
            q["captureSet"] = d.name
            q["screenPass"] = (
                q["before"]["largestConnected"] >= threshold
                and q["trial"]["largestConnected"] < threshold
                and q["trial"]["supportPixels"] >= min_support
            )
            entries.append(q)
    ok = bool(entries) and all(q["screenPass"] for q in entries)
    print(json.dumps({
        "scope": "Fixed-view raster diagnostic; manual, shape, live gesture, and real-device checks are separate.",
        "sourceCommit": a.source_commit,
        "threshold": threshold,
        "minSupportPixels": min_support,
        "screenPass": ok,
        "releaseEligible": False,
        "comparisons": entries,
    }, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
