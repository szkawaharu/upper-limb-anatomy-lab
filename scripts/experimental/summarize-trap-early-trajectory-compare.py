"""Compare optional archived early motion, not a release candidate."""
import json,runpy
from pathlib import Path
from PIL import Image,ImageDraw
root=Path('test-results/edge-frames')
frames=json.loads((root/'frames.json').read_text())
assert len(frames)==45
by={(q['mode'],q['key']['leg'],q['key']['angle']):q for q in frames}
v=runpy.run_path('experiment/scripts/experimental/check-trap-edge-visible.py')
board=Image.new('RGB',(1440,525),'white')
draw=ImageDraw.Draw(board); rows=[]
angles=[11,12,13,14,15]
modes=['original','earlyReference','hidden']
for leg in ('up','down'):
    for angle in sorted({a for m,l,a in by if l==leg}):
        old,test,h=[by[m,leg,angle] for m in modes]
        for rr in (test,h):v['camera_match'](rr['camera'],old['camera'])
        om,tm,hm=[v['red'](root/rr['name']) for rr in (old,test,h)]
        c=dict(leg=leg,angle=angle,anchoredCropCalibration=angle==15)
        try:
            c.update(ordinary=v['eval_case'](om,hm,om),earlyTrial=v['eval_case'](om,hm,tm))
        except AssertionError:
            if angle==15:raise
            c['noComparableReferenceCrop']=True
        if angle==15:
            assert c['ordinary']['tip'] and c['earlyTrial']['passed'],c
        rows.append(c);print('EARLY_TRIAL_COMPARISON '+json.dumps(c),flush=True)
        if leg=='up' and angle in angles:
            i=angles.index(angle)
            for j,rr in enumerate((old,test,h)):
                im=Image.open(root/rr['name']).convert('RGB').crop((385,418,713,797))
                im.thumbnail((276,151)); x=i*288;y=j*175
                draw.text((x+4,y+2),f'{angle}deg {modes[j]}',fill='black');board.paste(im,(x,y+18))
board.save(root/'early-matched-rear.jpg',quality=95)
(root/'early-screen-diagnostics.json').write_text(json.dumps(dict(releaseEligible=False,rows=rows),indent=2)+'\n')
