"""Measure and present forward/reverse browser samples, not continuous proof."""
import json,runpy
from pathlib import Path
from PIL import Image,ImageDraw
d=Path('test-results/edge-frames')
rows=json.loads((d/'frames.json').read_text())
v=runpy.run_path('experiment/scripts/experimental/check-trap-edge-visible.py')
native=[q for q in rows if q['mode']=='native']
assert len(native)==36
def get(a,m):
    return next(q for q in rows if q['angle']==a and q['view']=='back' and q['mode']==m)
notes=[]
for q in (x for x in native if x['view']=='back'):
    old,hidden=[get(q['angle'],m) for m in ('original','hidden')]
    v['camera_match'](q['camera'],old['camera']);v['camera_match'](q['camera'],hidden['camera'])
    o,h,t=[v['red'](d/a['name']) for a in (old,hidden,q)]
    notes.append(dict(leg=q['key']['branch'],angle=q['angle'],old=v['eval_case'](o,h,o),
                      native=v['eval_case'](o,h,t)))
    print('FULL_BRIDGE_SCREEN '+json.dumps(notes[-1]),flush=True)
(d/'full-bridge-score.json').write_text(json.dumps(notes,indent=2))
board=Image.new('RGB',(1440,560),'white');draw=ImageDraw.Draw(board)
for j,(branch,view) in enumerate([('out','back'),('back','back'),('out','oblique'),('back','oblique')]):
    for i,a in enumerate((15,15.25,15.5,15.75,16)):
        q=next(q for q in native if q['key']['branch']==branch and q['angle']==a and q['view']==view)
        im=Image.open(d/q['name']).convert('RGB')
        im=im.crop((365,418,755,815)).resize((134,121))
        x=i*288;y=j*140
        draw.text((x+2,y+1),f'{a} {branch}/{view}',fill='black');board.paste(im,(x,y+15))
board.save(d/'full-bridge-comparison.jpg',quality=94)
