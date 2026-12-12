
import json
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
d=Path('test-results/edge-frames')
rows=json.loads((d/'frames.json').read_text());assert len(rows)==32
angles=[45+i/2 for i in range(8)]
table=Image.new('RGB',(8*220,4*240),(20,25,32));ink=ImageDraw.Draw(table)
stats=[]
for v,view in enumerate(('back','oblique')):
    by=[[r for r in rows if r['view']==view and r['key']['branch']==b] for b in ('control','relief')]
    assert all([r['angle'] for r in a]==angles for a in by)
    for i,angle in enumerate(angles):
        arrays=[]
        for n,a in enumerate(by):
            im=Image.open(d/a[i]['name']).convert('RGB'); arrays.append(np.asarray(im,dtype='i2'))
            y=(2*v+n)*240;x=i*220
            table.paste(im.crop((330,300,850,836)).resize((216,220),Image.Resampling.LANCZOS),(x,y+20))
            ink.text((x+3,y+2),f"{view} {a[i]['key']['branch']} {angle}",fill='white')
        delta=np.max(np.abs(arrays[0]-arrays[1]),axis=2)
        if angle not in [45.5,48.0]:assert not np.any(delta)
        stats.append(dict(view=view,angle=angle,pixelsChanged=int((delta>0).sum()),
                          pixelsChangedByMoreThanEight=int((delta>8).sum())))
table.save(d/'selective-headroom-comparison.jpg',quality=94)
(d/'comparison-metrics.json').write_text(json.dumps(stats,indent=2)+'\n')
print('SELECTIVE_HEADROOM_VISUAL '+json.dumps(stats),flush=True)
