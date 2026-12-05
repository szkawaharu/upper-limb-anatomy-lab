"""Regression checks for volume-preserving stretch and snapshot provenance."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "trap_stretch", ROOT / "scripts/experimental/audit-v077-trap-stretch.py")
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


class StretchAudit(unittest.TestCase):
    def test_volume_preserving_distortion_is_detected(self):
        transforms = np.array([np.eye(3), np.diag([2.5, 0.4, 1])])
        result, outside = audit.measure(transforms, np.array([0, 2]))
        self.assertEqual(outside.tolist(), [False, True])
        self.assertEqual(result["outsideVolumeCount"], 0)
        self.assertEqual(result["outsideByFixedVertices"], [0, 0, 1, 0, 0])
        self.assertEqual(result["maxConditionCell"], 1)
        self.assertAlmostEqual(result["maxConditionF"], 6.25)
        with self.assertRaisesRegex(ValueError, "nonpositive"):
            audit.measure(np.array([np.diag([-1, 1, 1])]), np.array([0]))

    def test_path_and_snapshot_hash(self):
        with tempfile.TemporaryDirectory() as temp:
            dirs = [Path(temp) / str(i) for i in range(4)]
            for folder in dirs:
                folder.mkdir()
            rest = np.vstack((np.zeros(3), np.eye(3)))
            grid = dirs[1] / "targets.json"
            grid.write_text("{}")
            grid_hash = audit.digest(grid)

            def frame(folder, i):
                file = folder / f"{i}.npz"
                np.savez(file, index=i, rest=rest, tets=[[0, 1, 2, 3]], fixed=[0],
                         faces=[[0, 1, 2]], center=[0, 0, 0], classes=[0, -1, -1, -1],
                         nodes=rest)
                return {"file": file.name, "sha256": audit.digest(file), "index": i}

            def report(i, payload):
                path = dirs[i] / "report.json"
                path.write_text(json.dumps(payload))
                return audit.digest(path)

            indices = audit.INDICES
            prefix = report(0, {"initial": frame(dirs[0], 0),
                                "rows": [frame(dirs[0], i//4) for i in indices[1:22]]})
            bridge = report(1, {"resumeSourceReportSHA256": prefix, "frameGridSha256": grid_hash,
                                "rows": [frame(dirs[1], i) for i in indices[22:24]]})
            last = [frame(dirs[2], i) for i in indices[24:]]
            final = report(2, {"sourceReportSha256": bridge, "frameGridSha256": grid_hash,
                               "completed": True, "rows": last})
            report(3, {"sourceReportSha256": final, "frameGridSha256": grid_hash,
                       "completed": True, "independentReverseSolve": True,
                       "neutralReturnPassed": True, "seedSha256": last[-1]["sha256"],
                       "rows": [frame(dirs[3], i) for i in indices[-2::-1]]})
            outcome = audit.audit(dirs)
            self.assertFalse(outcome["continuousStretchCertified"])
            for stage in outcome["stages"].values():
                self.assertEqual(len(stage["knots"]), 27)
                self.assertEqual(len(stage["quarterSamples"]), 78)
            (dirs[3] / "0.npz").write_bytes(b"not the verified snapshot")
            with self.assertRaisesRegex(ValueError, "snapshot hash mismatch"):
                audit.audit(dirs)


if __name__ == "__main__":
    unittest.main()
