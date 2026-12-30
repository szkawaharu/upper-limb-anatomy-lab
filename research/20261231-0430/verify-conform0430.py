"""Independent actual WebKit raw RGBA, same-body camera/rig, upload
identity and visible contour comparison. Only static 30° research
frames, no physical phone or full continuous operation claim."""
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np,json,gzip,hashlib
D=Path('work0430');O=D/'results';R=D/'actual-conform';H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(R/'receipt.json'));m=json.load(open(D/'render-payload/conform-manifest0430.json'));prior=json.load(gzip.open('work0400/results/actual-shared0400-receipt.json.gz'));assert r['complete']and not r['errors']and not r['releaseReady']and len(r['frames'])==16;imgs=[]
for i,f in enumerate(r['frames']):
 im=np.array(Image.open(R/f'trap-compare-{i}.png').convert('RGBA'));assert im.shape==(620,740,4)and H(im[::-1].tobytes())==f['capture']['sha']and f['capture']['err']==0 and len(f['visible'])==17;imgs.append(im)
 if i<12:
  for k in ('camera','fullPose','bones','visible'):assert f[k]==r['frames'][(i//4)*4][k]
 for x in f['draws']:
  q=next(z for z in m['rows']if z['kind']==x['kind']and z['angle']==x['angle']and f['mode']in z['modes']);assert x['faces']==3*q['faces']
assert len(r['uploads'])==11
for u in r['uploads']:
 q=next(x for x in m['rows']if x['kind']==u['kind']and x['angle']==u['angle']and x['modes']==u['modes']);assert q['positionSHA']==u['positionSHA']and q['facesSHA']==u['indexSHA']and q['vertices']==u['vertices']and q['faces']==u['faces']and u['indexExact']
for i,j in ((0,0),(1,2),(4,3),(5,5)):assert r['frames'][i]['capture']['sha']==prior['frames'][j]['capture']['sha'],(i,j)
for i,j in ((3,12),(0,13),(14,15)):
 assert np.array_equal(imgs[i],imgs[j]);assert all(r['frames'][i][k]==r['frames'][j][k]for k in ('camera','fullPose','bones','visible'))
def beige(im):
 r,g,b=np.moveaxis(im[:,:,:3].astype(float),-1,0);return (r>=g)&(g>=b)&(g>70)&(g>r*.70)&(b>g*.60)
def fg(im):
 bg=im[30,700,:3].astype(int);return np.any(np.abs(im[:,:,:3].astype(int)-bg)>4,axis=2)
rows=[]
for base in (0,4,8):
 stock=imgs[base];five=imgs[base+2];ref=imgs[base+3]
 for i in range(base,base+4):
  f=r['frames'][i];bb=beige(imgs[i]);mask=fg(imgs[i]);flap=fg(stock)&~fg(five);roi=np.s_[157:203,335:403];row={'angle':f['angle'],'yaw':f['yaw'],'mode':f['mode'],'changedVsStock':int(np.any(imgs[i]!=stock,2).sum()),'changedVsFive':int(np.any(imgs[i]!=five,2).sum()),'foregroundDifferenceVsFive':int((mask!=fg(five)).sum()),'beigeROI':int(bb[155:235,320:450].sum()),'oldStockForegroundROI':int(flap[roi].sum()),'oldStockResidualROI':int((flap&mask)[roi].sum()),'jsMs':f['capture']['js'],'finishMs':f['capture']['finish']};rows.append(row);print(row,flush=True)
out={'scope':__doc__,'rows':rows,'rawFrames':len(imgs),'priorStockFourExact':True,'returnFallbackExact':True,'uploads':r['uploads'],'releaseReady':False};(O/'actual-conform0430-proof.json').write_text(json.dumps(out,indent=2));(O/'actual-conform0430-receipt.json.gz').write_bytes(gzip.compress((R/'receipt.json').read_bytes(),mtime=0))
mont=Image.new('RGB',(1200,660),'white');dr=ImageDraw.Draw(mont)
for j,base in enumerate((0,4,8)):
 for i in range(4):
  k=base+i;f=r['frames'][k];im=Image.fromarray(imgs[k]).convert('RGB').crop((200,70,550,340));im.thumbnail((285,194));x=i*300;y=j*220;mont.paste(im,(x+(285-im.width)//2,y+22));dr.text((x+8,y+4),f"{f['angle']}° yaw {f['yaw']} | {f['mode']}",fill='black')
mont.save(O/'actual-conform0430-crop.jpg',quality=90)
