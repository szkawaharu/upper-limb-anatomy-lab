"""Matched old/new views to look for visual regressions after relief."""
import json
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
d=Path('test-results/edge-frames')
rows=json.loads((d/'frames.json').read_text());assert len(rows)==36
table=Image.new('RGB',(9*220,4*240),(20,25,32))
ink=ImageDraw.Draw(table)
for c,view in enumerate(('back','oblique')):
    def imgs(rec):return Image.open(d/rec['name']).convert('RGB').crop((330,300,850,836))
    pair=[]
    for n,label in enumerate(('control','relief')):
        ordered=[r for r in rows if r['view']==view and r['key']['branch']==label]
        assert [q['angle'] for q in ordered]==[45,48.5,49,49.25,49.5,49.75,50,50.25,50.5]
        pair.append(np.asarray(imgs(ordered[0])))
        for i,q in enumerate(ordered):
            x=i*220;y=(2*c+n)*240
            table.paste(imgs(q).resize((216,220),Image.Resampling.LANCZOS),(x,y+20))
            ink.text((x+3,y+2),f"{view} {label} {q['angle']}",fill='white')
    assert np.array_equal(*pair),'same exact 45-degree splice must render identically'
table.save(d/'quantized-relief-comparison.jpg',quality=93)
print('EDGE_QUANTIZED_VISUAL '+json.dumps({'frames':len(rows),'matchedSpliceBothViews':True}),flush=True)
