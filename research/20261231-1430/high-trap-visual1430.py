"""Verified exact high-angle raw frames, shoulder crop comparison:
coarse beige proxy, not semantic segmentation or absence of tissue."""
from PIL import Image,ImageDraw
from pathlib import Path
import numpy as np,hashlib,json
D=Path('../grid1400/actual-trap-result');r=json.load(open(D/'receipt.json'));assert r['complete']and len(r['frames'])==23
roi=(315,135,485,263);M=Image.new('RGB',(5*340,2*280),'white');d=ImageDraw.Draw(M);rows=[]
def beige(img):
 R,G,B=np.moveaxis(img[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
for iy,ix in enumerate([0,15]):
 stock=None
 for j in range(5):
  i=ix+j;c=r['frames'][i];a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert hashlib.sha256(a[::-1].tobytes()).hexdigest()==c['capture']['sha']
  a=a[roi[1]:roi[3],roi[0]:roi[2]];z=beige(a)
  if j==0:stock=z
  row={'angle':c['angle'],'yaw':c['yaw'],'mode':c['mode'],'ROI':roi,'beigeProxy':int(z.sum()),'newVsStock':int((z&~stock).sum()),'removedVsStock':int((stock&~z).sum())};rows.append(row)
  d.text((j*340+3,iy*280+3),f"{c['angle']} {c['mode']} beige={row['beigeProxy']}",fill='black');M.paste(Image.fromarray(a).convert('RGB').resize((340,256)),(j*340,iy*280+22))
M.save(D/'high-trap-crop1430.jpg',quality=95)
(D/'high-trap-visual1430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print(rows)
