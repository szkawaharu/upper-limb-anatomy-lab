"""Diagnose the same-pose join from the new 13-degree return to the existing 12-degree return."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from material_pose import boundary_targets

SHAPE_GUARD = .001
OLD_GRID = '6dd3ae1570761993d6a6d65fe06658c1b038a6057e8d1a99d22d205f51fc8e8d'
OLD_RETURN_GRID = 'a86fd799dbb19bf3a973bbd834f4ef6fc646cbaad9dee15f88ecd64abfe0b516'
OLD_SHAPE = '8b9d9b97cd655f02ecdd686be18c47dd341f3c952927b5f23f59616294be168a'
NEW_GRID = '33c147618e2a497ffdb3e6a0b0a8482461368969ec16c18d7e5ae1a44c00c33d'
NEW_START = '47ae85a34a5e04a1a3d8de4379f322dfc9e9843199c76a811e8a5c477c1d1e22'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs(folder, grid_sha, index, snapshot_sha):
    report = json.loads((folder / 'report.json').read_text())
    grid_path = folder / 'targets.json'
    assert sha(grid_path) == report['frameGridSha256'] == grid_sha
    assert report['completed'] and not report['productAccepted']
    assert report['lastAcceptedIndex'] == index and report['lastAcceptedDeg'] == 12
    grid = json.loads(grid_path.read_text())
    assert grid['poses'][-1]['elev'] == 12 and grid['poses'][-1]['index'] == index
    row = report['rows'][-1]
    path = folder / row['file']
    assert path.parent == folder and row['elev'] == 12 and row['index'] == index and row['passed']
    assert sha(path) == row['sha256'] == snapshot_sha
    with np.load(path, allow_pickle=False) as file:
        assert int(file['index']) == index
        mesh = {k: file[k].copy() for k in ('rest', 'tets', 'faces', 'fixed', 'classes', 'center', 'nodes')}
    return report, grid, mesh


def quantify(x, y, surface_count, shoulder_edge):
    d = np.linalg.norm(x.astype(np.float32).astype(float) - y.astype(np.float32).astype(float), axis=1)
    assert np.isfinite(d).all() and shoulder_edge.any()
    s = d[:surface_count]
    high = int(np.argmax(s))
    return dict(surfaceMaxMm=float(s[high]), shoulderEdgeMaxMm=float(s[shoulder_edge].max()),
                volumeNodesMaxMm=float(d.max()), worstSurfaceVertex=high,
                worstIsShoulderEdge=bool(shoulder_edge[high]),
                verticesOverGuard=int((s > SHAPE_GUARD).sum()),
                joinSurfaceGuardMm=SHAPE_GUARD, shapeMatched=bool(s[high] <= SHAPE_GUARD))


def self_test():
    x = np.zeros((3, 3))
    y = x.copy()
    assert quantify(x, y, 2, np.array([True, False]))['shapeMatched']
    y[1, 0] = .002
    r = quantify(x, y, 2, np.array([True, False]))
    assert not r['shapeMatched'] and r['shoulderEdgeMaxMm'] == 0 and r['verticesOverGuard'] == 1


def audit(args):
    new_report, new_g, new_mesh = inputs(args.new, NEW_GRID, 6, args.new_sha)
    old_report, old_g, old_mesh = inputs(args.baseline, OLD_GRID, 8, OLD_SHAPE)
    assert new_report['sourceRunId'] == 47979225194 and new_report['seedSha256'] == NEW_START
    assert new_report['direction'] == 'independent-return' and not old_report['rejected']
    assert new_report['fixtureSha256'] == old_report['fixtureSha256']
    prior = 0
    for row in new_report['rows']:
        assert row['passed'] and row['fromIndex'] == prior and row['index'] - prior in (1, 2)
        prior = row['index']
    assert prior == 6
    r12_path = args.old_return / 'targets.json'
    assert sha(r12_path) == OLD_RETURN_GRID
    r12 = json.loads(r12_path.read_text())
    old_return_report = json.loads((args.old_return / 'report.json').read_text())
    assert old_return_report['completed'] and old_return_report['direction'] == 'independent-return'
    assert old_return_report['seedSha256'] == OLD_SHAPE and old_return_report['frameGridSha256'] == OLD_RETURN_GRID
    pose = r12['poses'][0]
    def actual(d):
        return {k: v for k, v in d.items() if k != 'index'}
    assert actual(new_g['poses'][-1]) == actual(old_g['poses'][-1]) == actual(pose)
    assert new_g['worldUnitsPerMm'] == old_g['worldUnitsPerMm'] == r12['worldUnitsPerMm']
    assert all(np.array_equal(new_mesh[k], old_mesh[k]) for k in new_mesh if k != 'nodes')
    r, faces, fixed = (old_mesh[k] for k in ('rest', 'faces', 'fixed'))
    target = boundary_targets(r, fixed, old_mesh['classes'], pose, old_mesh['center'], old_g['worldUnitsPerMm'])
    assert all(np.linalg.norm(m['nodes'][fixed] - target, axis=1).max() < 1e-9 for m in (new_mesh, old_mesh))
    n = int(faces.max() + 1)
    assert n == 23187 and len(faces) == 46402
    rest = r[:n]
    q = (rest - rest.min(axis=0)) / np.ptp(rest, axis=0)
    result = quantify(new_mesh['nodes'], old_mesh['nodes'], n, (q[:, 0] >= .75) & (q[:, 1] <= .06))
    result.update(angle=12, shapeOnly=True, contactChecked=False, productAccepted=False,
                  descendingSnapshotSha256=args.new_sha, oldReturnSeedSha256=OLD_SHAPE)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('V077_RETURN13_JOIN12 ' + json.dumps(result, allow_nan=False), flush=True)
    if not result['shapeMatched']:
        raise SystemExit(2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--new', type=Path)
    parser.add_argument('--baseline', type=Path)
    parser.add_argument('--old-return', type=Path)
    parser.add_argument('--new-sha')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    self_test()
    if args.self_test:
        return
    if any(v is None for v in (args.new, args.baseline, args.old_return, args.new_sha, args.output)):
        parser.error('all input, SHA and output arguments are required')
    audit(args)


if __name__ == '__main__':
    main()
