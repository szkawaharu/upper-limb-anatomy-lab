"""Score only matched archived snapshots; no range or release verdict."""
import json,runpy
from pathlib import Path
from PIL import Image,ImageDraw
root=Path('test-results/edge-frames')
rs=json.loads((root/'frames.json').read_text())
v=runpy.run_path('experiment/scripts/experimental/check-trap-edge-visible.py')
get=lambda a,w,m:next(x for x in rs if x['angle']==a and x['view']==w and x['mode']==m)
board=Image.new('RGB',(1050,560),'white');draw=ImageDraw.Draw(board)
for i,a in enumerate((15.25,15.5,15.75,16)):
    old,hidden,native=[get(a,'back',q) for q in ('original','hidden','native')]
    for t in (hidden,native):v['camera_match'](old['camera'],t['camera'])
    om,hm,nm=[v['red'](root/t['name']) for t in (old,hidden,native)]
    print('ARCHIVED_BRIDGE_SCREEN '+json.dumps(dict(angle=a,diagnostic=True,
        ordinary=v['eval_case'](om,hm,om),candidate=v['eval_case'](om,hm,nm))),flush=True)
    for j,rr in enumerate((old,native,get(a,'oblique','native'))):
        im=Image.open(root/rr['name']).convert('RGB')
        crop=(380,420,725,800)
        im=im.crop(crop);im.thumbnail((250,165))
        x=i*262;y=j*185
        draw.text((x+2,y+1),f'{a}deg '+('old rear','native rear','native oblique')[j],fill='black')
        board.paste(im,(x,y+16))
board.save(root/'bridge-matched.jpg',quality=95)
