"""Matched-image comparison boards for the 30–41 degree contour."""
import json
from pathlib import Path
from PIL import Image, ImageDraw
d=Path('test-results/edge-frames')
rows=json.loads((d/'frames.json').read_text()); assert len(rows)==36
for view in ('back','oblique'):
    table=Image.new('RGB',(6*260,3*270),(20,25,32))
    ink=ImageDraw.Draw(table)
    for y,mode in enumerate(('original','hidden','native')):
        rr=[r for r in rows if r['view']==view and r['mode']==mode]
        assert [k['angle'] for k in rr]==[30,32,34,36,38,41]
        for x,q in enumerate(rr):
            im=Image.open(d/q['name']).convert('RGB').crop((330,300,850,836))
            table.paste(im.resize((250,250),Image.Resampling.LANCZOS),(x*260,y*270+18))
            ink.text((x*260+4,y*270+2),f"{view} {mode} {q['angle']}",fill='white')
    table.save(d/f'wide-{view}.jpg',quality=93)
print('EDGE_WIDE_VISUAL '+json.dumps({'captureCount':36,'visualJudgmentPending':True}))
