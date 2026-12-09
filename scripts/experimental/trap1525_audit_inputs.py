"""Pinned input chain for independent continuous audits of the 15–15.25 degree pilot."""
import json
import re
from trap15_audit_inputs import FINAL15_BASELINE_SHA, FINAL15_RUN, GRID_SHA, sha

PREFLIGHT_RUN = 48337266477
SOLVE_RUN = 48349869494
SEED_AUDIT_RUN = 48160514851
NEW_GRID_SHA = 'c5008834ba4547ee505d83840ab4718a889612bba4c2278472fe4578d627ad9c'
ANGLES = [15, 15.125, 15.25]
ALLOWED = [(0, 1), (0, 2), (1, 2)]

def chain(rows, rejected):
    pairs = [(r['fromIndex'], r['index']) for r in rows]
    assert pairs in ([(0, 2)], [(0, 1), (1, 2)])
    assert all(type(i) is int and type(j) is int for i, j in pairs)
    assert all(r['passed'] is True and r['elev'] == ANGLES[r['index']] for r in rows)
    assert [(r['fromIndex'], r['index']) for r in rejected] == ([(0, 2)] if len(pairs) == 2 else [])
    assert all(r['passed'] is False for r in rejected)
    return pairs

def load(folder, name):
    return json.loads((folder / name).read_text())

def entries(seed, ext, expected_hashes):
    p, f = (load(d, 'report.json') for d in (seed, ext))
    assert p['completed'] is True and p['lastAcceptedIndex'] == 8 and p['lastAcceptedDeg'] == 15
    assert f['completed'] is True and f['lastAcceptedIndex'] == 2 and f['lastAcceptedDeg'] == ANGLES[-1]
    assert f['boundedTargetIndex'] == 2 and f['boundedStageCompleted'] is True
    assert f['continuousBoneDepthCertified'] is False
    assert p['productAccepted'] is f['productAccepted'] is False
    assert p['direction'] == f['direction'] == 'forward'
    assert f['sourceRunId'] == FINAL15_RUN and f['sourceReportSha256'] == sha(seed / 'report.json')
    assert f['fixtureSha256'] == p['fixtureSha256']
    assert f['equilibriumToleranceMm'] == .001 and f['innerIterations'] == 300 and f['stretchStrength'] == 1000
    assert f['rhoSchedule'] == [300., 1000., 3000., 5000., 7500., 10000.]
    assert f['forwardAuditRunId'] == SEED_AUDIT_RUN
    assert f['adaptiveGrid'] == dict(primaryIndices=[2], bisectIndices=[1], preflightRunId=PREFLIGHT_RUN, seedAuditRunId=SEED_AUDIT_RUN)
    assert p['frameGridSha256'] == sha(seed / 'targets.json') == GRID_SHA
    assert f['frameGridSha256'] == sha(ext / 'targets.json') == NEW_GRID_SHA
    before, after = (load(d, 'targets.json') for d in (seed, ext))
    assert {k:v for k,v in before.items() if k != 'poses'} == {k:v for k,v in after.items() if k != 'poses'}
    assert before['poses'][-1] == {**after['poses'][0], 'index':8}
    assert after['axial'] == after['neck'] == 0 and [x['elev'] for x in after['poses']] == ANGLES
    assert all(x['index'] == i and x['plane'] == 0 and x['backend'] == 'validated-field' for i, x in enumerate(after['poses']))
    head = p['rows'][-1]
    assert head['elev'] == 15 and head['index'] == 8 and head['file'] == 'accepted-005-index-008.npz'
    assert head['sha256'] == f['seedSha256'] == FINAL15_BASELINE_SHA
    pairs = chain(f['rows'], f['rejected'])
    assert all(re.fullmatch('[0-9a-f]{64}', x) for x in expected_hashes)
    assert [x['sha256'] for x in f['rows']] == list(expected_hashes)
    result = [(seed, head)] + [(ext, r) for r in f['rows']]
    for root, row in result:
        path = root / row['file']
        assert path.parent == root and path.suffix == '.npz'
        assert row['passed'] is True and sha(path) == row['sha256']
    return result, pairs

def selftest():
    def row(i, j, ok=True):
        return dict(fromIndex=i, index=j, elev=ANGLES[j], passed=ok)
    direct = [row(0, 2)]
    split = [row(0, 1), row(1, 2)]
    fail = [row(0, 2, False)]
    assert chain(direct, []) == [(0, 2)]
    assert chain(split, fail) == [(0, 1), (1, 2)]
    for a,b in (([], []), (split, []), (direct, fail), (split[::-1], fail), ([row(0, 1)], []), (fail, []), (split, direct)):
        try:
            chain(a,b)
        except AssertionError:
            continue
        raise RuntimeError('accepted an invalid extension chain')
    print('V077_TRAP1525_CHAIN_SELFTEST 2 valid and 7 invalid chains')

if __name__ == '__main__':
    selftest()
