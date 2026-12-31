"""Actual lower-pose rendered shoulder crop and conservative beige /
foreground proxies. Qualitative review separate from numerical passes."""
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np,json,hashlib
D=Path('../grid1400/actual-trap-lower-result');r=json.load(open(D/'receipt.json'));assert r['complete']and len(r['frames'])==24
M=Image.new('RGB',(4*360,2*286),'white');d=ImageDraw.Draw(M);rows=[]
def beige(img):
 R,G,B=np.moveaxis(img[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
roi=(315,135,495,265)
for i,j in enumerate([0,6,12,18]):
 iy=i//2;ix=(i%2)*2;stock=None
 for q in [0,1]:
  c=r['frames'][j+q];a=np.array(Image.open(D/f'trap-compare-{j+q}.png').convert('RGBA'));assert hashlib.sha256(a[::-1].tobytes()).hexdigest()==c['capture']['sha'];a=a[roi[1]:roi[3],roi[0]:roi[2]];z=beige(a)
  if q==0:stock=z
  row={'angle':c['angle'],'yaw':c['yaw'],'mode':c['mode'],'ROI':roi,'beigeProxy':int(z.sum()),'newVsStock':int((z&~stock).sum()),'removedVsStock':int((stock&~z).sum())};rows.append(row);d.text(((ix+q)*360+3,iy*286+4),f"{c['angle']} {c['mode']} beige={row['beigeProxy']}",fill='black');M.paste(Image.fromarray(a).convert('RGB').resize((360,260)),((ix+q)*360,iy*286+22))
M.save(D/'lower-trap-crop1430.jpg',quality=95);(D/'lower-trap-visual1430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print(rows)
