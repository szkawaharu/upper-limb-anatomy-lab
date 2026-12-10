"""Make a matched-view contact sheet and measure 16-degree rear screen support."""
import json, runpy
from pathlib import Path
from PIL import Image
root=Path('test-results/edge-frames')
records=json.loads((root/'frames.json').read_text())
assert len(records)==18
module=runpy.run_path('experiment/scripts/experimental/check-trap-edge-visible.py')
masks=[module['red'](root/f'16-back-{m}.png') for m in ('original','hidden','native')]
print('EDGE_NATIVE_REAR_16 '+json.dumps({
    k:module['eval_case'](masks[0],masks[1],p) for k,p in zip(('original','hidden','native'),masks)
}),flush=True)
sheet=Image.new('RGB',(900,6*328),(18,22,28))
from PIL import ImageDraw
marks=ImageDraw.Draw(sheet)
for i,(angle,view) in enumerate((a,v) for a in (16,30,90) for v in ('back','oblique')):
    for j,mode in enumerate(('original','hidden','native')):
        im=Image.open(root/f'{angle}-{view}-{mode}.png').convert('RGB')
        crop=im.crop((330,300,850,836)).resize((296,306),Image.Resampling.LANCZOS)
        sheet.paste(crop,(j*300,i*328+19))
        marks.text((j*300+5,i*328+2),f'{angle} deg / {view} / {mode}',fill='white')
sheet.save(root/'matched-shoulders.jpg',quality=90)
