"""Verify ordinary WebKit raw pixels, unchanged source binding arrays,
candidate/stock joint transforms, deterministic fallback and offline replay
of all 17 muscle buffers; visual-geometry diagnostic only."""
import json,sys,hashlib,numpy as np
from pathlib import Path
from PIL import Image,ImageDraw
mode=sys.argv[1];P=Path('work0730')/(mode+'-ci');R=Path('/tmp/ac-stock0730'if mode=='coupled'else '/tmp/ac-pivot-stock0730');O=Path('work0730/results')
H=lambda b:hashlib.sha256(b).hexdigest()
x=json.load(open(P/'receipt.json'));rec=json.load(open(R/'receipt.json'));assert x['complete']and not x['errors']and rec['allPassed'];sources={q['id']:q for q in rec['source']};rows=[];mismatch=[]
for i,r in enumerate(x['rows']):
 im=Image.open(P/f'ac-{i}.png').convert('RGBA');raw=np.asarray(im)[::-1].copy().tobytes();assert H(raw)==r['capture']['sha'],(i,H(raw),r['capture']['sha']);assert len(r['visible'])==17 and r['capture']['err']==0
 rmode=r['mode'];p=next((q for q in rec['poses']if q['angle']==r['a']and q['mode']==rmode),None)
 # exact source identity independent of candidate pose.
 for q in r['muscles']:
  b=sources[q['id']]['files'];assert q['restSHA']==b['rest']['sha']and q['facesSHA']==b['faces']['sha']and q['weightsSHA']==b['weights']['sha']
  if p and p['files'][q['id']]['sha']!=q['positionsSHA']:mismatch.append({'frame':i,'muscle':q['id'],'mode':rmode,'actualSHA':q['positionsSHA'],'offlineSHA':p['files'][q['id']]['sha']})
  assert p is not None
 rows.append({'frame':i,'angle':r['a'],'plane':r['plane'],'yaw':r['yaw'],'mode':rmode,'rawSHA':r['capture']['sha'],'sourceHashes':len(r['muscles']),'guardHits':r['guardHits'],'connection':{k:r['connections'][k]for k in ['acGapMm','scGapMm','ghGapMm']},'newACGapMm':r.get('newACGapMm')})
# Actual matched silhouette in right shoulder crop. Whole image comparison
# included but not treated as contour acceptance. Record all foreground
# deltas and row-wise lateral changes.
def mask(i):
 im=np.asarray(Image.open(P/f'ac-{i}.png').convert('RGB'));return np.max(np.abs(im.astype(int)-np.array([14,23,37])),axis=2)>8
pairs=[]
for i in range(0,8,2):
 a,b=mask(i),mask(i+1);pairs.append({'angle':rows[i]['angle'],'yaw':315,'removedForeground':int((a&~b).sum()),'addedForeground':int((b&~a).sum())})
for i in [8,10]:
 a,b=mask(i),mask(i+1);pairs.append({'angle':135,'yaw':rows[i]['yaw'],'removedForeground':int((a&~b).sum()),'addedForeground':int((b&~a).sum())})
ims=[]
for i in [0,1,2,3,4,5,6,7,8,9,10,11]:
 im=Image.open(P/f'ac-{i}.png').convert('RGB');W,Hh=im.size;im.thumbnail((420,450));ims.append((i,im))
w=max(im.width for i,im in ims);h=max(im.height for i,im in ims)+30;c=Image.new('RGB',(w*4,h*3),'#e9e9e9');d=ImageDraw.Draw(c)
for j,(i,im)in enumerate(ims):
 a=(j%4)*w;b=(j//4)*h;d.text((a+5,b+4),f'{rows[i]["angle"]}deg yaw{rows[i]["yaw"]} {rows[i]["mode"]}',fill='black');c.paste(im,(a,b+26))
c.save(O/f'{mode}-ac-montage0730.jpg',quality=90)
out={'scope':__doc__,'mode':mode,'frames':rows,'offlineMismatch':mismatch,'visualForeground':pairs,'sourceChecks':sum(r['sourceHashes']for r in rows),'releaseReady':False};(O/f'{mode}-ac-proof0730.json').write_text(json.dumps(out,indent=2));print('frames',len(rows),'sourceChecks',out['sourceChecks'],'offlineMismatch',len(mismatch));print(pairs)
if mismatch:print(mismatch[:6])
