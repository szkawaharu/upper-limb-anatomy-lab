"""Audit each actually rendered rear frame and create a matched motion sheet."""
import json,runpy
from pathlib import Path
from PIL import Image,ImageDraw
root=Path('test-results/edge-frames')
rs=json.loads((root/'frames.json').read_text())
assert len(rs)==34
m=runpy.run_path('experiment/scripts/experimental/check-trap-edge-visible.py')
row=lambda a,v,k:next(x for x in rs if x['angle']==a and x['view']==v and x['mode']==k)
coil=[r for r in rs if r['mode']=='native' and r['view']=='back']
for q in coil:
    pair=[row(q['angle'],'back',z) for z in ('original','hidden')]
    for t in pair: m['camera_match'](q['camera'],t['camera'])
    o,h=(m['red'](root/t['name']) for t in pair)
    u=m['red'](root/q['name'])
    print('EDGE_MOTION_REAR '+json.dumps({'branch':q['key']['branch'],'angle':q['angle'],
          'original':m['eval_case'](o,h,o),'native':m['eval_case'](o,h,u)}),flush=True)
canvas=Image.new('RGB',(5*224,4*242),(18,22,28))
draw=ImageDraw.Draw(canvas)
for i,view in enumerate(('back','oblique')):
    for j,branch in enumerate(('out','back')):
        for k,q in enumerate(r for r in rs if r['mode']=='native' and r['view']==view and r['key']['branch']==branch):
            y=(i*2+j)*242
            im=Image.open(root/q['name']).convert('RGB').crop((330,300,850,836)).resize((220,218),Image.Resampling.LANCZOS)
            canvas.paste(im,(k*224,y+18))
            draw.text((k*224+3,y+2),f"{view} / {branch} / {q['angle']}",fill='white')
canvas.save(root/'trajectory-views.jpg',quality=90)
