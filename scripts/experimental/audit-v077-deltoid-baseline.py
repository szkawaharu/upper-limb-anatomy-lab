"""Reconcile the right middle deltoid 90-degree reference before using it in v0.77."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]/"docs/validation/v076/contact-reference"
SNAP="df1c8cf43019ab23c98619c305f8319677c8a86096d31e39a970af68e32aeebc"
META="9a66872e0b99753f1aa207a50294818fdb3965f0d74729ce2830ee4c79d3bcf8"
BASE="test-results/v076-plc-surface-refined-mid-acromial-18/contact/reference-e90-p0-k30"


def require(ok, why):
    if not ok:
        raise ValueError(why)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def reconcile(root=ROOT, snapshot=None):
    def read(name):
        return json.loads((root/name).read_text())
    c=read("deltoid-90/comparison.json")
    d=read("deltoid-contact.json")
    b=read("deltoid-contact-bones.json")
    s=read("deltoid-surface-samples.json")
    p=read("deltoid-precision-audit.json")
    require(digest(root/"deltoid-contact.json")==META,"the archived contact metadata changed")
    require(c["inputs"][BASE+".npz"]==p["inputs"][BASE+".npz"]==d["snapshotSha256"]==
            b["inputSha256"]==s["inputSha256"]==SNAP,"mixed geometry snapshots")
    require(c["inputs"][BASE+".json"]==p["inputs"][BASE+".json"]==META,"mixed metadata")
    require(c["packetSha256"]==p["packetSha256"],"mixed renderer artifacts")
    require(all(q["experimental"] and not q["accepted"] for q in (c,d,b,s,p)),
            "archived experiment unexpectedly claims acceptance")
    require(all(q.get("pose",q.get("target"))["elev"]==90 and
                q.get("pose",q.get("target"))["plane"]==0 for q in (c,d,b,s,p)),
            "not 90 degrees in the v0.76 abduction plane")
    require(b["modelId"]==s["modelId"]=="v60DeltMid","wrong muscle")
    if snapshot is not None:
        require(digest(snapshot)==SNAP,"snapshot is not the historical binary")
    rows=s["rows"]
    bone_ids=("FMA13395.stl","FMA23130.stl")
    categories={"vertex":38712,"edge-midpoint":116130,"face-centroid":77420}
    require(len(rows)==6 and {(r["bone"],r["samples"]) for r in rows}==
            {(k,c) for k in bone_ids for c in categories},"incomplete contact coverage")
    require(all(r["count"]==categories[r["samples"]] and r["increaseOverPointOneMm"]==0
                for r in rows),"unexpected archived sample results")
    runtime=p["initialAudit"]["float32"]
    require(runtime["topology"]["closed"] and runtime["selfIntersectionStatus"]=="not-evaluated" and
            not runtime["physicalVolumeVerified"],"runtime audit scope changed")
    return {
        "sourceSnapshotSha256":SNAP,"archivedReportSha256":META,
        "snapshotByteIdentityVerified":snapshot is not None,
        "requiredInputSha256":d["inputSha256"],
        "restAndBoundaryMustMatchForComparison":True,
        "surfaceVolumeRatio":runtime["volumeRatio"],"surfaceAreaRatio":runtime["areaRatio"],
        "surfaceEdgeRatio":runtime["edgeRatio"],"rigidAttachmentMaxMm":runtime["attachmentMaxMm"],
        "cageJQuantiles":d["contactHistory"][-1]["minimization"]["cageJQuantiles"],
        "sampledDepthIncreaseMm":{k:max(r["maxDepthIncreaseMm"] for r in rows if r["bone"]==k)
                                   for k in bone_ids},
        "maxRestDepthMm":{k:max(r["maxRestDepthMm"] for r in rows if r["bone"]==k)
                          for k in bone_ids},
        "continuousContactVerified":False,"surfaceSelfIntersectionVerified":False,
        "allElementVolumeVerified":False,"productAccepted":False,
    }


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--snapshot",type=Path)
    a=ap.parse_args()
    print(json.dumps(reconcile(snapshot=a.snapshot),indent=2,allow_nan=False))
