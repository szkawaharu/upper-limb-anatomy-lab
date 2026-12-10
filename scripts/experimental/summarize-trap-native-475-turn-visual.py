"""Matched path samples, including identical rendering at the exact reversal."""
import json
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
d=Path('test-results/edge-frames')
rows=json.loads((d/'frames.json').read_text());assert len(rows)==36
table=Image.new('RGB',(9*180,4*200),(20,25,32))
ink=ImageDraw.Draw(table)
for c,view in enumerate(('back','oblique')):
    def imgs(z):return Image.open(d/z['name']).convert('RGB').crop((330,300,850,836))
    for n,direction in enumerate(('out','back')):
        ordered=[r for r in rows if r['view']==view and r['key']['branch']==direction]
        if direction=='out':last=ordered[-1]
        else:
            assert np.array_equal(np.asarray(imgs(last)),np.asarray(imgs(ordered[0]))),'same exact reversal frame rendered differently'
        for i,q in enumerate(ordered[:9]):
            x=i*180; y=(2*c+n)*200
            table.paste(imgs(q).resize((176,180),Image.Resampling.LANCZOS),(x,y+18))
            ink.text((x+3,y+2),f"{view} {direction} {q['angle']}",fill='white')
table.save(d/'475-turn-motion.jpg',quality=92)
print('EDGE_475_TURN_VISUAL '+json.dumps({'frames':36,'sameReversalInBothViews':True}),flush=True)
