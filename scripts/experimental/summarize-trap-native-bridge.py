"""Matched bridge views; no geometry or real-device certificate."""
from pathlib import Path
from PIL import Image,ImageDraw
import json
root=Path('test-results/edge-frames')
r=json.loads((root/'frames.json').read_text()); assert len(r)==26
frames=[16,18,21,24,27,30]
for view in ('back','oblique'):
    sheet=Image.new('RGB',(4*224,3*244),(20,24,30)); draw=ImageDraw.Draw(sheet)
    for j,angle in enumerate(frames):
        for i,mode in enumerate(('original','native')):
            row,=[z for z in r if z['angle']==angle and z['mode']==mode and z['view']==view]
            x=(2*(j%2)+i)*224;y=(j//2)*244
            draw.text((x+3,y+3),f'{angle} degrees / {mode}',fill='white')
            p=Image.open(root/row['name']).convert('RGB').crop((330,300,850,836)).resize((220,220),Image.Resampling.LANCZOS)
            sheet.paste(p,(x,y+20))
    sheet.save(root/f'bridge-{view}.jpg',quality=92)
print('EDGE_BRIDGE_VISUAL_FRAMES '+json.dumps(dict(frames=frames,views=['back','oblique'],framesCaptured=len(r))),flush=True)
