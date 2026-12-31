"""Matched raw actual image proxy of newly exposed pale bone pixels versus
stock and cleared pixels; no medical or exact tissue classification claim.
Only eroded interior pixels in the reference pass are counted.
"""
from pathlib import Path
import numpy as np,json,sys
from PIL import Image,ImageDraw
from scipy.ndimage import binary_erosion
D=Path(sys.argv[1]);T=Path(sys.argv[2])if len(sys.argv)>2 else None
def image(p):return np.array(Image.open(p).convert('RGBA'))
rows=[]
for view in ['oblique','default315','lateral']:
 bone=image(D/f'bone-{view}.png');stock=image(D/f'stock-{view}.png');rgb=bone[:,:,:3].astype(int)
 pale=(rgb[:,:,0]>=rgb[:,:,1])&(rgb[:,:,1]>=rgb[:,:,2])&(rgb[:,:,0]>65)&(rgb[:,:,1]>45)&(rgb[:,:,0]-rgb[:,:,1]<45)
 mask=binary_erosion(pale,structure=np.ones((3,3),bool))
 if view=='oblique':
  roi=np.zeros_like(mask);roi[270:620,195:480]=True;mask &= roi
 elif view=='lateral':
  roi=np.zeros_like(mask);roi[260:620,190:500]=True;mask &= roi
 base=mask&np.all(bone==stock,axis=2)
 for mode in ['fixed','slide']:
  im=image(D/f'{view}-{mode}-normal.png');q=mask&np.all(bone==im,axis=2)
  new=q&~base;clear=base&~q
  row={'view':view,'mode':mode,'stockPixels':int(base.sum()),'candidatePixels':int(q.sum()),'newlyExposedPixels':int(new.sum()),'clearedPixels':int(clear.sum()),'unchangedExposed':int((q&base).sum())}
  over=im.copy();over[new,:3]=[255,180,0];over[clear,:3]=[40,255,170];Image.fromarray(over).convert('RGB').save(D/f'delta-{view}-{mode}.jpg',quality=95)
  if T:
   fn='sequence-'+('0'if mode=='fixed'else '2')+'.png' if view=='lateral'else f'90-{view}-{mode}.png'
   z=image(T/fn);assert z.shape==im.shape
   nxt=mask&np.all(bone==z,axis=2)
   row['newTangentPixels']=int(nxt.sum());row['newTangentExposedVsStock']=int((nxt&~base).sum());row['newTangentClearedVsStock']=int((base&~nxt).sum());row['tangentNewVsPrior']=int((nxt&~q).sum());row['tangentClearedVsPrior']=int((q&~nxt).sum())
  rows.append(row)
out={'scope':__doc__,'rows':rows,'releaseReady':False}
(D/'visible-bone-delta1030.json').write_text(json.dumps(out,indent=2));print(out)
