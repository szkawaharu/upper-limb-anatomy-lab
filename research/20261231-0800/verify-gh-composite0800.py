"""Actual ordinary WebKit source body vs verified CPU source replay.
Independent raw pixel and all 17 source/position hashes, no release claim."""
import json,hashlib,numpy as np
from pathlib import Path
from PIL import Image,ImageDraw
P=Path('work0800/gh-composite-ci');R=Path('/tmp/gh-composite-stock0800');O=Path('work0800/results');H=lambda b:hashlib.sha256(b).hexdigest()
x=json.load(open(P/'receipt.json'));rec=json.load(open(R/'receipt.json'));assert x['complete']and not x['errors']and rec['allPassed'];sources={q['id']:q for q in rec['source']};rows=[];mismatch=[]
for i,r in enumerate(x['rows']):
 im=Image.open(P/f'gh-{i}.png').convert('RGBA');assert H(np.asarray(im)[::-1].copy().tobytes())==r['capture']['sha'];assert len(r['visible'])==17 and r['capture']['err']==0
 p=next(q for q in rec['poses']if q['angle']==r['a']and q['plane']==r['plane']and q['axial']==r['axial']and q['mode']==r['mode'])
 for q in r['muscles']:
  b=sources[q['id']]['files'];assert q['restSHA']==b['rest']['sha']and q['facesSHA']==b['faces']['sha']and q['weightsSHA']==b['weights']['sha']
  if p['files'][q['id']]['sha']!=q['positionsSHA']:mismatch.append({'frame':i,'muscle':q['id'],'actualSHA':q['positionsSHA'],'offlineSHA':p['files'][q['id']]['sha']})
 rows.append({'frame':i,'angle':r['a'],'plane':r['plane'],'axial':r['axial'],'yaw':r['yaw'],'mode':r['mode'],'rawSHA':r['capture']['sha'],'sourceHashes':len(r['muscles']),'guardHits':r['guardHits'],'connection':{k:r['connections'][k]for k in ['acGapMm','scGapMm','ghGapMm']}})
def pixels(i):return np.asarray(Image.open(P/f'gh-{i}.png').convert('RGB')).astype(int)
def mask(i):return np.max(np.abs(pixels(i)-np.array([14,23,37])),axis=2)>8
pairs=[]
for i in range(0,6,2):
 a,b=mask(i),mask(i+1);A,B=pixels(i),pixels(i+1);pairs.append({'angle':rows[i]['angle'],'plane':rows[i]['plane'],'axial':rows[i]['axial'],'removedForeground':int((a&~b).sum()),'addedForeground':int((b&~a).sum()),'differentRGBPixels':int(np.any(A!=B,axis=2).sum())})
ims=[]
for i in range(6):
 im=Image.open(P/f'gh-{i}.png').convert('RGB');im.thumbnail((420,450));ims.append((i,im))
w=max(im.width for i,im in ims);h=max(im.height for i,im in ims)+30;c=Image.new('RGB',(w*2,h*3),'#e9e9e9');d=ImageDraw.Draw(c)
for j,(i,im)in enumerate(ims):
 a=(j%2)*w;b=(j//2)*h;d.text((a+5,b+4),f'{rows[i]["angle"]}deg plane{rows[i]["plane"]} axial{rows[i]["axial"]} {rows[i]["mode"]}',fill='black');c.paste(im,(a,b+26))
c.save(O/'gh-composite-montage0800.jpg',quality=90)
out={'scope':__doc__,'frames':rows,'offlineMismatch':mismatch,'visualForeground':pairs,'sourceChecks':sum(r['sourceHashes']for r in rows),'releaseReady':False};(O/'gh-composite-render-proof0800.json').write_text(json.dumps(out,indent=2));print('frames',len(rows),'sourceChecks',out['sourceChecks'],'offlineMismatch',len(mismatch),pairs)
if mismatch:print(mismatch[:8])
