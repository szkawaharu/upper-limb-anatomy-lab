"""Independent exact matched body image pixel comparison for three static research candidates.
Color count is an approximate diagnostic, not anatomical segmentation or clinical acceptance."""
from pathlib import Path as P
from PIL import Image,ImageDraw
import numpy as np,json,hashlib
D=P('recovery1229-0930/bonevisual');D=next(x.parent for x in D.rglob('receipt.json'));O=P('recovery1229-0930/visualind');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(D/'receipt.json'));assert r['complete'] and not r['releaseReady'] and len(r['frames'])==2
rows=[]
for frame in r['frames']:
 view=frame['view'];assert frame['elev']==0
 for x in frame['postUpload']:assert x['exactUpload'] and x['vertices']==22025 and x['faces']==44010
 for mode,items in frame['cuffUploads'].items():assert len(items)==2 and all(x['exactUpload'] for x in items)
 a={k:np.asarray(Image.open(D/f'{view}-{k}.png').convert('RGB'))for k in ['stock','DQS','AL','bone','stock-return']}
 assert np.array_equal(a['stock'],a['stock-return'])
 p={'view':view,'stockReturnChangedPixels':0,'changedPixels':{},'imageSHA':{k:H((D/f'{view}-{k}.png').read_bytes())for k in a},'sourceUploadExact':True}
 for x,y in [('stock','DQS'),('DQS','AL'),('DQS','bone'),('AL','bone'),('stock','bone')]:p['changedPixels'][x+'/'+y]=int(np.any(a[x]!=a[y],axis=2).sum())
 if view=='lateral':
  p['beigeColorDiagnostic']={}
  for k in ['stock','DQS','AL','bone']:
   t=a[k][425:720,265:565].astype(int);R,G,B=t[:,:,0],t[:,:,1],t[:,:,2];p['beigeColorDiagnostic'][k]=int(((R>=105)&(R>G+3)&(G>B+3)&(R-G<65)&(G-B<80)).sum())
 rows.append(p)
tags=['stock','DQS','AL','bone','AL-tint','bone-tint'];out=Image.new('RGB',(300*len(tags),320),'white');draw=ImageDraw.Draw(out)
for i,tag in enumerate(tags):
 im=Image.open(D/f'lateral-{tag}.png').convert('RGB').crop((265,425,565,720));out.paste(im,(i*300,24));draw.text((i*300+6,6),f'0 deg / {tag} (research)',fill='black')
out.save(O/'shoulder-review.jpg',quality=92)
tags=['stock','DQS','AL','bone','bone-tint'];out=Image.new('RGB',(350*len(tags),625*2),'white');draw=ImageDraw.Draw(out)
for j,view in enumerate(['opposite','lateral']):
 for i,tag in enumerate(tags):
  im=Image.open(D/f'{view}-{tag}.png').convert('RGB');im.thumbnail((350,595));out.paste(im,(i*350,j*625+30));draw.text((i*350+7,j*625+7),f'{view} / {tag}',fill='black')
out.thumbnail((1600,1400));out.save(O/'full-body-review.jpg',quality=82,optimize=True)
report={'scope':'Same-body matched static ordinary Chromium images; original geometry, no physical device. Beige ROI is approximate color only.','rows':rows,'releaseReady':False};(O/'receipt.json').write_text(json.dumps(report,indent=2));print('VISUAL_PROOF',json.dumps(report),flush=True)

