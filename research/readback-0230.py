"""Independent decoded PNG equality for completed research CI artifacts,
plus neutral interface visual review thumbnail. No application change."""
from pathlib import Path as P
import hashlib,json,base64,io
import numpy as np
from PIL import Image
W=P('test-results/v077-readback-0230');W.mkdir(parents=True,exist_ok=True);H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def compare(a,b):
 x=np.asarray(Image.open(a).convert('RGBA'));y=np.asarray(Image.open(b).convert('RGBA'));assert x.shape==y.shape,(a,b,x.shape,y.shape);return int((x!=y).any(2).sum())
out={'scope':__doc__,'runs':[]}
for name,kind,run in [('old-heavy','interrupt',52345724299),('yield-full','complete',52348346991),('yield-heavy','interrupt',52348347087)]:
 A=W/name;r=json.loads((A/'receipt.json').read_text());assert r['complete']
 result={'run':run,'kind':kind,'receiptSHA':H(A/'receipt.json'),'rows':[],'initial':[]}
 if kind=='complete':
  assert r['stageSeedHit'] and len(r['rows'])==8
  for row in r['static']:
   result['initial'].append(dict(phase=row['phase'],cap=row['cap'],diffPixels=compare(A/(row['phase']+'-initial-high-reference.png'),A/'cap0-1-initial-high-reference.png')))
  for row in r['rows']:
   idx=0 if row['angle']==55 else 1;phase=row['phase'];id=row['id'];result['rows'].append(dict(phase=phase,cap=row['cap'],angle=row['angle'],lowDiffPixels=compare(A/f'{phase}-{id}-low.png',A/f'ref-{idx}-low.png'),highDiffPixels=compare(A/f'{phase}-{id}-high.png',A/f'ref-{idx}-high.png'),trusted=row['trusted']))
 else:
  assert r['interruptSafe'] and len(r['rows'])==4
  for row in r['rows']:
   p=row['phase'];result['rows'].append(dict(phase=p,cap=row['cap'],angle=55,lowDiffPixels=compare(A/f'{p}-final-low.png',A/f'{p}-reference-low.png'),highDiffPixels=compare(A/f'{p}-final-high.png',A/f'{p}-reference-high.png'),trusted=row['trusted'],stale=len(row['stale']),seed50=len(row['seed50'])))
 assert all(x['diffPixels']==0 for x in result['initial'])
 assert all(x['lowDiffPixels']==0 and x['highDiffPixels']==0 and x['trusted'] for x in result['rows']);out['runs'].append(result)
A=W/'neutral';r=json.loads((A/'receipt.json').read_text());assert r['complete'] and len(r['rows'])==3
out['neutral']={'receiptSHA':H(A/'receipt.json'),'imageSHA':H(A/'neutral-interface-review.png'),'rows':r['rows'],'axes':r['boneAxes'],'sourceReceiptSHA':r['sourceReceiptSHA'],'ACAtlasLandmarkMm':r['ACAtlasLandmarkMm']}
q=Image.open(A/'neutral-interface-review.png').convert('RGB');q.thumbnail((1250,1100));p=W/'neutral-preview.jpg';q.save(p,quality=85,optimize=True);out['neutral']['reviewPreviewSHA']=H(p)
(W/'independent-review.json').write_text(json.dumps(out,indent=2))
# Small preview for visual inspection even if cloud computer unavailable.
b=base64.b64encode(p.read_bytes()).decode()
for i in range(0,len(b),24000):print('NEUTRAL_PREVIEW_PART',i//24000,b[i:i+24000],flush=True)
print('READBACK0230',json.dumps({k:v for k,v in out.items()if k!='neutral'},separators=(',',':')),flush=True)
print('NEUTRAL_READBACK',json.dumps({k:v for k,v in out['neutral'].items()if k!='rows'},separators=(',',':')),flush=True)
