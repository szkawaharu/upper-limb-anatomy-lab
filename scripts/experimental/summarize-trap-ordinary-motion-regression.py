"""Artifact-only visual baseline and control. No numeric release verdict."""
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import binary_dilation
from PIL import Image,ImageDraw
d=Path('test-results/edge-frames')
frames=json.loads((d/'frames.json').read_text())
by={(r['mode'],r['key']['leg'],r['key']['angle']):r for r in frames}
assert len(by)==len(frames)==50
board=Image.new('RGB',(1470,360),'white')
draw=ImageDraw.Draw(board)
def rgb(row):
    im=Image.open(d/row['name']).convert('RGB')
    w,h=im.size
    return im.crop((int(.33*w),int(.21*h),int(.61*w),int(.40*h)))
answers=[]
for leg in ('up','down'):
    for a in sorted({a for m,l,a in by if l==leg}):
        a1,b1=by['original',leg,a],by['hidden',leg,a]
        assert a1['seen']['cameraRig']==b1['seen']['cameraRig']
        x,y=rgb(a1),rgb(b1)
        o=np.asarray(x,dtype=np.int16)
        h=np.asarray(y,dtype=np.int16)
        red=lambda a:(a[:,:,0]>1.25*a[:,:,1]+7)&(a[:,:,0]>1.22*a[:,:,2]+7)
        # Estimate newly exposed muscle where hidden control shows background.
        # This is a repeatable signal, not proof that a given red edge is a defect.
        bg=(h[:,:,0]<34)&(h[:,:,1]<45)&(h[:,:,2]<65)&(h[:,:,2]>h[:,:,0]+8)
        nearOther=~bg
        mask=red(o)&~binary_dilation(nearOther,iterations=2)
        counts=np.count_nonzero(mask,axis=0)
        idx=np.flatnonzero(counts>=3)
        result=dict(leg=leg,angle=a,exposedRedAreaPx=int(mask.sum()),leftmost=int(idx[0]) if len(idx) else None,
          rightmost=int(idx[-1]) if len(idx) else None)
        answers.append(result)
        print('MOTION_EDGE_BASELINE '+json.dumps(result),flush=True)
        if leg=='up' and a in (11,12,13,14,15,16,18):
            i=[11,12,13,14,15,16,18].index(a)
            for row,im in enumerate((x,y)):
                im.thumbnail((205,155))
                xx=i*210; yy=row*180
                draw.text((xx,yy+2),f'{a}deg '+('normal' if row==0 else 'upper trap hidden'),fill='black')
                board.paste(im,(xx,yy+19))
board.save(d/'baseline-contact-sheet.jpg',quality=92)
(d/'ordinary-motion-edge-scores.json').write_text(json.dumps(dict(releaseGate=False,coverage='sampled rise and reverse, WebKit only',rows=answers),indent=2)+'\n')
