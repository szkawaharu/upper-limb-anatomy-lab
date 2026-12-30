"""Independent actual WebKit screenshot raw RGBA, matching same body
and exact candidate upload receipts. Static visual comparison only."""
from pathlib import Path
import json,gzip,hashlib
import numpy as np
from PIL import Image,ImageDraw
D=Path('work0400');O=D/'results';R=D/'actual-shared';H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(R/'receipt.json'));m=json.load(open(D/'render-payload/shared-manifest0400.json'));old=json.load(gzip.open('work0330/results/flow-actual0330-receipt.json.gz'));broad=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));assert r['complete']and not r['errors']and len(r['frames'])==16 and not r['releaseReady'];imgs=[]
for i,f in enumerate(r['frames']):
 im=np.array(Image.open(R/f'trap-compare-{i}.png').convert('RGBA'));assert im.shape==(620,740,4)and H(im[::-1].tobytes())==f['capture']['sha'] and f['capture']['err']==0 and len(f['visible'])==17;imgs.append(im)
 for k in ('camera','fullPose','bones','visible'):
  assert f[k]==r['frames'][(i//3)*3][k] if i<12 else True
 for x in f['draws']:
  row=next(q for q in m['rows']if q['kind']==x['kind']and q['angle']==x['angle']and f['mode'] in q['modes']);assert x['faces']==3*row['faces']
assert len(r['uploads'])==7
for u in r['uploads']:
 q=next(x for x in m['rows']if x['kind']==u['kind']and x['angle']==u['angle']and x['modes']==u['modes']);assert q['positionSHA']==u['positionSHA']and q['facesSHA']==u['indexSHA']and q['vertices']==u['vertices']and q['faces']==u['faces']and u['indexExact']
for i,j in ((0,0),(1,3),(3,4),(4,6)):
 assert r['frames'][i]['capture']['sha']==old['frames'][j]['capture']['sha'],(i,j)
for i in (6,9):
 f=r['frames'][i];q=next(x for x in broad['stockFrames']if x['angle']==f['angle'] and x['yaw']==f['yaw']);assert q['capture']['sha']==f['capture']['sha']
for i,j in ((2,12),(0,13),(14,15)):
 assert np.array_equal(imgs[i],imgs[j]);assert all(r['frames'][i][k]==r['frames'][j][k]for k in ('camera','fullPose','bones','visible'))
def fg(x):
 bg=x[30,700,:3].astype(int);return np.any(np.abs(x[:,:,:3].astype(int)-bg)>4,axis=2)
def beige(x):
 r,g,b=np.moveaxis(x[:,:,:3].astype(float),-1,0);return (r>=g)&(g>=b)&(g>70)&(g>r*.70)&(b>g*.60)
rows=[]
for i,j,k in ((0,1,2),(3,4,5),(6,7,8),(9,10,11)):
 for n in (i,j,k):
  mask=fg(imgs[n]);bb=beige(imgs[n]);oldflap=fg(imgs[i])&~fg(imgs[j]);roi=np.s_[157:203,335:403];rows.append({'angle':r['frames'][n]['angle'],'yaw':r['frames'][n]['yaw'],'mode':r['frames'][n]['mode'],'changedVsStock':int(np.any(imgs[n]!=imgs[i],2).sum()),'changedVsSingleOrPrior':int(np.any(imgs[n]!=imgs[j],2).sum()),'beigeROI':int(bb[155:235,320:450].sum()),'oldFlapForegroundROI':int(oldflap[roi].sum()),'oldFlapResidualROI':int((oldflap&mask)[roi].sum())})
q={'scope':__doc__,'actualRawFrames':len(imgs),'uploads':r['uploads'],'priorExactStockAndSingle':True,'returnFallbackExact':True,'rows':rows,'releaseReady':False};(O/'actual-shared0400-proof.json').write_text(json.dumps(q,indent=2));(O/'actual-shared0400-receipt.json.gz').write_bytes(gzip.compress((R/'receipt.json').read_bytes(),mtime=0));print(json.dumps(rows,indent=2))
mont=Image.new('RGB',(1050,840),'white');dr=ImageDraw.Draw(mont)
for i,ids in enumerate([(0,1,2),(3,4,5),(6,7,8),(9,10,11)]):
 for j,n in enumerate(ids):
  f=r['frames'][n];pic=Image.fromarray(imgs[n]).convert('RGB').crop((200,70,550,340));pic.thumbnail((330,184));x=j*350;y=i*210;mont.paste(pic,(x+(330-pic.width)//2,y+21));dr.text((x+8,y+4),f"{f['angle']}° yaw {f['yaw']} | {f['mode']}",fill='black')
mont.save(O/'actual-shared0400-crop.jpg',quality=90)
