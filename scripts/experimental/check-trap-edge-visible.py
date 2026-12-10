"""Pinned rear 15-degree screen-space check. It is not a geometry/contact audit."""
import argparse
import json
from pathlib import Path
import numpy as np
from PIL import Image

def red(p):
    r,g,b=np.asarray(Image.open(p).convert('RGB')).astype(np.int16).transpose(2,0,1)
    assert r.shape==(1992,1170)
    return (r>60)&(r-g>25)&(r-b>10)

def row(root, show=True, preview=False):
    matches=[r for r in json.loads((root/'frames.json').read_text())
             if r['view']=='back' and r['angle']==15 and r['shown']==show and r['active']==preview]
    assert len(matches)==1
    r=matches[0]
    assert r['selectedElevation']=='15' and r['rig']['enabled']==preview
    assert r['rig']['suppressed'] is False
    assert r['camera']['canvas']==[390,664] and r['camera']['yaw']==0
    assert r['camera']['pitch']==.12 and r['camera']['cameraAuto'] is False
    assert '取得済み' in r['muscleStatus'] and '取得中' not in r['muscleStatus']
    f=root/r['name']
    assert f.parent==root
    return red(f),r

def camera_match(a,b):
    assert a['canvas']==b['canvas']
    for k in ['yaw','pitch','zoom','target']:
        np.testing.assert_allclose(a[k],b[k],rtol=0,atol=1e-8)

def nose_delta(a,b):
    # These coordinates apply only to the pinned framing and 3x DPR.
    def roof(mask):
        z=mask[630:760,569:593]
        return np.where(z.any(axis=0),z.argmax(axis=0)+630,760)
    return np.maximum(roof(b)-roof(a),0)

def eval_case(old,hidden, test):
    pix=nose_delta(test,hidden)
    columns=pix>=14
    streak=max((len(seg) for seg in ''.join('1' if x else '0' for x in columns).split('0')),default=0)
    coverage=[]
    for ya,yb,xa,xb in [(365,640,465,660),(690,810,550,690)]:
        support=(old&~hidden)[ya:yb,xa:xb]
        assert support.sum()>=20, 'visibility ROI no longer grounded'
        amount=np.count_nonzero(test[ya:yb,xa:xb]&support)/support.sum()
        coverage.append(float(amount))
    visible=coverage[0]>=.60 and coverage[1]>=.40
    tip=(streak>=4 and int(np.maximum(pix-10,0).sum())>=28)
    return dict(tip=bool(tip),visible=bool(visible),coverage=coverage,peak=int(pix.max()),
                longRun=streak,excessArea=int(np.maximum(pix-10,0).sum()),passed=bool(visible and not tip))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('pinned',type=Path)
    p.add_argument('--candidate',type=Path)
    args=p.parse_args()
    old,o=row(args.pinned)
    hidden,h=row(args.pinned,False)
    preview,e=row(args.pinned,True,True)
    camera_match(o['camera'],h['camera'])
    camera_match(o['camera'],e['camera'])
    results={k:eval_case(old,hidden,test) for k,test in [('old',old),('hidden',hidden),('previewPositiveControlOnly',preview)]}
    print(json.dumps(results,sort_keys=True),flush=True)
    assert results['old']['visible'] and results['old']['tip'] and not results['old']['passed']
    assert not results['hidden']['tip'] and not results['hidden']['visible'] and not results['hidden']['passed']
    if args.candidate:
        candidate,c=row(args.candidate)
        camera_match(o['camera'],c['camera'])
        r=eval_case(old,hidden,candidate)
        print(json.dumps({'candidate':r}),flush=True)
        assert r['passed'], 'tip or missing-muscle screen-space guard failed'

if __name__=='__main__': main()
