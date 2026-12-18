"""Fixed-camera visual diagnostic for the already observed right shoulder fold.
No clinical or geometry acceptance inference. It is not a general detector:
ROIs are hand-selected from matched 530 x 455 rendered views.
"""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
from PIL import Image

ROIS={'back':(188,325,258,362),'oblique':(40,255,86,284)}
ANGLES=(46,47,48,47,46)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rgb(p):
    im=np.asarray(Image.open(p).convert('RGB'),dtype=np.int16)
    assert im.shape==(455,530,3), (p,im.shape)
    return im
def measure(im,roi,shift=(0,0),threshold=100):
    x0,y0,x1,y1=roi;dx,dy=shift
    px=im[y0+dy:y1+dy,x0+dx:x1+dx];r,g,b=px.transpose(2,0,1)
    red=(r>1.3*g)&(r>1.2*b)&(r>35)
    return dict(red=int(red.sum()),darkRed=int((red&(r<threshold)).sum()))

def audit(root):
    summary=json.loads((root/'summary.json').read_text())
    assert summary['fixedCamera'] and summary['matchedBonesAndOtherMuscleState']
    assert not summary['allNewGeometryPins']['rejectedDiagnostic']['preliminaryAccepted']
    assert not summary['releaseEligible']
    report=dict(scope='Visual-only fixed camera ROI diagnostic. The candidate is rejected by numerical geometry gates. No publication/real-device/continuous motion acceptance.',
                summarySHA=sha(root/'summary.json'),candidateSHA=summary['allNewGeometryPins']['rejectedDiagnostic']['candidateSHA'],views={})
    for mode,roi in ROIS.items():
        result=dict(roi=roi,metric='darkRed' if mode=='back' else 'red',frames=[])
        metric=result['metric'];f={}
        for case in ('prior','bridge'):
            f[case]=[rgb(root/mode/f'{case}-{i}.png') for i in range(5)]
        for i,angle in enumerate(ANGLES):
            p,b=f['prior'][i],f['bridge'][i]
            a=measure(p,roi);z=measure(b,roi)
            result['frames'].append(dict(angle=angle,prior=a,diagnostic=z,priorSHA=sha(root/mode/f'prior-{i}.png'),diagnosticSHA=sha(root/mode/f'bridge-{i}.png'),pixelIdentical=bool(np.array_equal(p,b))))
        for i in (0,2,4):assert result['frames'][i]['pixelIdentical'],(mode,i)
        for case in f:assert np.array_equal(f[case][1],f[case][3])
        assert result['frames'][2]['prior'][metric]>result['frames'][0]['prior'][metric]
        # Sensitivity: vary manually selected ROI a few pixels and dark threshold.
        # This is a same-renderer diagnostic, not a calibrated classifier or gate.
        diffs=[]
        for dx in (-3,0,3):
            for dy in (-3,0,3):
                for th in (90,100,110):
                    vals=[measure(f[c][1],roi,(dx,dy),th)[metric] for c in ('prior','bridge')]
                    diffs.append(dict(dx=dx,dy=dy,threshold=th,prior=vals[0],diagnostic=vals[1],decrease=vals[0]-vals[1]))
        assert all(d['decrease']>0 for d in diffs),(mode,diffs)
        result['sensitivity']=dict(cases=len(diffs),minDecrease=min(d['decrease'] for d in diffs),maxDecrease=max(d['decrease'] for d in diffs),results=diffs)
        report['views'][mode]=result
    report['interpretation']='The visually observed fold is quantified in these exact views; metric changes cannot establish anatomically correct geometry or generalize across cameras.'
    report['releaseEligible']=False
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    report=audit(a.directory);a.output.write_text(json.dumps(report,indent=2))
    for view,v in report['views'].items():
        met=v['metric'];f=v['frames'][1];print(view,met,f['prior'][met],f['diagnostic'][met],v['sensitivity']['minDecrease'],v['sensitivity']['maxDecrease'])
