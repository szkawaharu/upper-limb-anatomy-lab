"""Detect the 90-degree spike introduced by the rejected bone-pushing patch."""
import json
import sys
from pathlib import Path
import numpy as np
from PIL import Image

prior,current=map(Path,sys.argv[1:3])
def row(folder,mode):
    return next(r for r in json.loads((folder/'frames.json').read_text()) if r['angle']==90 and r['mode']==mode)
def red(path):
    r,g,b=np.asarray(Image.open(path).convert('RGB'),dtype=np.int16).transpose(2,0,1)
    assert r.shape==(1992,1170)
    return (r>60)&(r-g>25)&(r-b>10)
def img(folder,mode,view):
    return red(folder/(row(folder,mode)['name'] if view=='rear' else mode+'-oblique-90.png'))
base_meta=row(prior,'metricLocal')['camera'];new_meta=row(current,'jointLocal')['camera']
for k in ('zoom','target','pitch','yaw','canvas'):
    np.testing.assert_allclose(base_meta[k],new_meta[k],rtol=0,atol=1e-8)

def compare(base,candidate,roi):
    ya,yb,xa,xb=roi
    def roof(mask):
        a=mask[ya:yb,xa:xb]
        return np.where(a.any(0),a.argmax(0)+ya,yb)
    d=np.maximum(0,roof(base)-roof(candidate))
    excess=int(np.maximum(d-8,0).sum())
    streak=max((len(x) for x in ''.join('1' if n>=14 else '0' for n in d).split('0')),default=0)
    coverage=float((base[660:760,xa:xb]&candidate[660:760,xa:xb]).sum()/max(1,base[660:760,xa:xb].sum()))
    return dict(peak=int(d.max()),streak=streak,extra=excess,coverage=coverage,addsKnownSpike=streak>=3 and excess>=25)
failed=[]
for view,roi in [('rear',(580,745,638,674)),('oblique',(575,745,375,407))]:
    base=img(prior,'metricLocal',view)
    negative=compare(base,img(prior,'faceMargin',view),roi)
    calibration=compare(base,img(current,'metricLocal',view),roi)
    candidate=compare(base,img(current,'jointLocal',view),roi)
    print('EDGE_90_VISUAL '+json.dumps(dict(view=view,knownBad=negative,currentReference=calibration,candidate=candidate)),flush=True)
    assert negative['addsKnownSpike'], 'known failure no longer detected'
    assert not calibration['addsKnownSpike'] and calibration['coverage']>=.95, 'reference capture mismatch'
    if candidate['addsKnownSpike'] or candidate['coverage']<.70:
        failed.append(view)
if failed:
    sys.exit('90-degree shape regression on '+', '.join(failed))
