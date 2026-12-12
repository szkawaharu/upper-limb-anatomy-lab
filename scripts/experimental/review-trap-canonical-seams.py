
"""Compare trial/ordinary transition using same-camera archived browser screenshots."""
import json,runpy
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
root=Path('test-results')
base=root/'bridge'
trial=root/'canonical'
out=root/'seam-review';out.mkdir(exist_ok=True)
rows=json.loads((base/'frames.json').read_text())
canonical=json.loads((trial/'canonical-validation.json').read_text())
assert len(canonical)==74
v=runpy.run_path('scripts/experimental/check-trap-edge-visible.py')
board=Image.new('RGB',(5*225,4*246),(20,25,32));draw=ImageDraw.Draw(board)
report=[]
for i,side in enumerate(('lower','upper')):
    selected=[14.875,15.,15.0625] if side=='lower' else [16.125,16.,15.9375]
    edge=selected[1]
    for j,view in enumerate(('back','oblique')):
        img=[]
        # Three actual slider frames at either side of the entry seam.
        for a in selected:
            row=next(r for r in canonical if r['view']==view and r['dir']=='out' and r['angle']==a)
            assert row['mode']==('ordinary-fallback' if a==selected[0] else 'canonical')
            img.append(trial/f'{view}-out-{a:g}.png')
        if side!='lower' or view!='oblique':
            orig=next(r for r in rows if r['view']==view and r['angle']==edge and r['mode']=='original')
            hide=next(r for r in rows if r['view']==view and r['angle']==edge and r['mode']=='hidden')
            img.extend([base/orig['name'],base/hide['name']])
            v['camera_match'](orig['camera'],hide['camera'])
        for k,p in enumerate(img):
            source=Image.open(p).convert('RGB')
            y=(i*2+j)*246
            draw.text((k*225+2,y+2),f"{side}/{view} "+[f'outside {selected[0]}',f'inside {selected[1]}',f'inside {selected[2]}','ordinary at seam','hidden at seam'][k],fill='white')
            board.paste(source.crop((350,420,795,852)).resize((224,222)),(k*225,y+23))
        if view!='back':continue
        masks=[v['red'](p) for p in img]
        # Calibrated tip metric at the exact seam only; shoulder pose differs
        # at neighbors, where this is a diagnostic, not acceptance evidence.
        tip0=v['eval_case'](masks[3],masks[4],masks[3])
        tip1=v['eval_case'](masks[3],masks[4],masks[1])
        peaks=[int(v['nose_delta'](m,masks[4]).max()) for m in masks[:3]]
        report.append(dict(seam=edge,ordinary=tip0,canonical=tip1,neighboringAngles=selected,diagnosticPeaks=peaks,
                           safeToEnableShortPathDirectly=tip0['passed'] and tip1['passed'] and abs(peaks[0]-peaks[1])<=4))
board.save(out/'canonical-seam-review.jpg',quality=94)
(out/'seam-review.json').write_text(json.dumps(report,indent=2)+'\n')
print('CANONICAL_SEAM_REVIEW '+json.dumps(report),flush=True)
