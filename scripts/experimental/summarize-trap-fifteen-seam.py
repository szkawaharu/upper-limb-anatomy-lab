import json,runpy
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np
d=Path('test-results/edge-frames'); t=Path('test-results/early-visual')
v=runpy.run_path('experiment/scripts/experimental/check-trap-edge-visible.py')
new=json.loads((d/'frames.json').read_text())
old=json.loads((t/'frames.json').read_text())
[ref]=[q for q in old if q['mode']=='earlyReference' and q['key']=={'leg':'up','angle':15}]
def q(angle,mode):
    return next(q for q in new if q['view']=='back' and q['angle']==angle and q['mode']==mode)
n=q(15,'native');v['camera_match'](n['camera'],ref['camera'])
o,h=(v['red'](d/q(15,m)['name']) for m in ('original','hidden'))
a=v['red'](d/n['name']);b=v['red'](t/ref['name'])
d1=a[370:810,440:710];d2=b[370:810,440:710]
j=float((d1&d2).sum()/max(1,(d1|d2).sum()))
out=dict(trial=v['eval_case'](o,h,b),native15=v['eval_case'](o,h,a),sameAngleRoiRedIoU=j,
         native1525=v['eval_case'](*[v['red'](d/q(15.25,m)['name']) for m in ('original','hidden','native')]))
print('FIFTEEN_SEAM_SCREEN '+json.dumps(out),flush=True)
(d/'fifteen-seam-screen.json').write_text(json.dumps(out,indent=2))
board=Image.new('RGB',(720,285),'white')
draw=ImageDraw.Draw(board)
for i,(path,label) in enumerate([(t/ref['name'],'15 trial'),(d/n['name'],'15 ordinary native'),(d/q(15.25,'native')['name'],'15.25 ordinary native')]):
    im=Image.open(path).convert('RGB').crop((370,390,725,805)); im.thumbnail((230,255))
    draw.text((i*240+2,3),label,fill='black');board.paste(im,(i*240,20))
board.save(d/'fifteen-seam-matched.jpg',quality=95)
