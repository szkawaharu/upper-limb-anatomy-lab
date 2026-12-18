"""Same-camera symptom metric at three independently verified test-only knots.
The finite sample cannot certify continuous appearance or a published range.
"""
from pathlib import Path
import hashlib,json,argparse,importlib.util
import numpy as np
module_path=Path(__file__).with_name('audit_trap_47_fixed_view_fold_pixels.py')
if not module_path.is_file():module_path=Path(__file__).with_name('audit-trap-47-fixed-view-fold-pixels-1808.py')
spec=importlib.util.spec_from_file_location('fold',module_path)
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
ANGLES=(46.9296875,46.93359375,46.9375,46.94140625,46.9375,46.93359375,46.9296875)
def audit(root,proof):
    s=json.loads((root/'summary.json').read_text());p=json.loads(proof.read_text())
    assert s['fixedCamera'] and s['matchedBonesAndOtherMuscleState'] and not s['releaseEligible']
    assert p['allIndependentGeometryChecksPassed']
    assert s['allNewGeometryPins']['fractional']['auditSHA']==f.sha(proof)
    assert s['allNewGeometryPins']['fractional']['pathSHA']==p['shapeSHA']
    assert p['counts']==dict(clavicle=37,scapula=37,surface=37)
    report=dict(scope='Independent geometry at three exact fractional knots plus fixed-camera fold-pixel symptom comparison. Test-only slider, no product release, integer47 or physical device verdict.',
                screenshotSummarySHA=f.sha(root/'summary.json'),independentProofSHA=f.sha(proof),shapeSHA=p['shapeSHA'],views={},releaseEligible=False)
    for view,roi in f.ROIS.items():
        metric='darkRed' if view=='back' else 'red'
        frames={m:[f.rgb(root/view/f'{m}-{i}.png') for i in range(7)] for m in ('prior','bridge')}
        indexes={m:json.loads((root/view/f'{m}-frames.json').read_text()) for m in frames}
        assert all(tuple(x['angle'] for x in rows)==ANGLES for rows in indexes.values())
        rec=[]
        for i,ang in enumerate(ANGLES):
            a,b=frames['prior'][i],frames['bridge'][i]
            prior=f.measure(a,roi)[metric];bridge=f.measure(b,roi)[metric]
            if i==3:assert np.array_equal(a,b)
            else:assert bridge<prior
            rec.append(dict(angle=ang,prior=prior,correctedTest=bridge,priorSHA=f.sha(root/view/f'prior-{i}.png'),correctedTestSHA=f.sha(root/view/f'bridge-{i}.png'),samePixels=bool(np.array_equal(a,b))))
        for m in frames:
            for j,k in [(0,6),(1,5),(2,4)]:assert np.array_equal(frames[m][j],frames[m][k])
        diffs=[]
        for i in (0,1,2):
            for dx in (-3,0,3):
                for dy in (-3,0,3):
                    for th in (90,100,110):
                        a=f.measure(frames['prior'][i],roi,(dx,dy),th)[metric]
                        b=f.measure(frames['bridge'][i],roi,(dx,dy),th)[metric]
                        diffs.append(a-b)
        assert min(diffs)>0
        report['views'][view]=dict(metric=metric,roi=roi,frames=rec,sensitivityCombinations=len(diffs),minDecrease=min(diffs),maxDecrease=max(diffs))
    return report
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('directory',type=Path);p.add_argument('proof',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
 report=audit(a.directory,a.proof);a.output.write_text(json.dumps(report,indent=2))
 for v,r in report['views'].items():
  print(v,r['metric'],[(x['angle'],x['prior'],x['correctedTest']) for x in r['frames'][:4]],'min sensitivity decrease',r['minDecrease'])
