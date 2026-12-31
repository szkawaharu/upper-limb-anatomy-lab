"""Matched actual raw WebKit bone-exposure proxy for common field vs
previous jointnear same model/pose/view. Not exact segmentation or
clinical/real-device/complete contact qualification."""
from pathlib import Path
import json,sys,numpy as np
from scipy.ndimage import binary_erosion
from PIL import Image,ImageDraw
R,B,E=map(Path,sys.argv[1:4]);mode=sys.argv[4]
assert json.load(open(E/'isolated-common-proof1200.json'))['rawFramesVerified']==9
assert json.load(open(B/'actual-proof.json'))['rawFramesVerified']==14
def im(p):return np.asarray(Image.open(p).convert('RGBA'))
def name(view,m,prior):
 return f'sequence-{(0 if m=="fixed" else 2)if prior else 0}.png' if view=='lateral' else f'90-{view}-{m}.png'
rows=[];M=Image.new('RGB',(3*370,3*330),'white');dr=ImageDraw.Draw(M)
for i,view in enumerate(['oblique','default315','lateral']):
 bone=im(R/f'bone-{view}.png');stock=im(R/f'stock-{view}.png');rgb=bone[:,:,:3].astype(int);pale=(rgb[:,:,0]>=rgb[:,:,1])&(rgb[:,:,1]>=rgb[:,:,2])&(rgb[:,:,0]>65)&(rgb[:,:,1]>45)&(rgb[:,:,0]-rgb[:,:,1]<45);mask=binary_erosion(pale,structure=np.ones((3,3),bool))
 if view=='oblique':roi=np.zeros_like(mask);roi[270:620,195:480]=True;mask&=roi
 elif view=='lateral':roi=np.zeros_like(mask);roi[260:620,190:500]=True;mask&=roi
 if view!='lateral':assert np.array_equal(stock,im(B/name(view,'stock',True)))and np.array_equal(stock,im(E/name(view,'stock',False)))
 p=im(B/name(view,mode,True));q=im(E/name(view,mode,False));base=mask&np.all(bone==stock,axis=2);a=mask&np.all(bone==p,axis=2);b=mask&np.all(bone==q,axis=2)
 rows.append({'view':view,'mode':mode,'priorExposedBeyondStock':int((a&~base).sum()),'commonExposedBeyondStock':int((b&~base).sum()),'newComparedPrior':int((b&~a).sum()),'clearedComparedPrior':int((a&~b).sum())})
 for j,(x,k)in enumerate([(stock,'stock'),(p,'prior jointnear'),(q,'common-map')]):
  v=Image.fromarray(x).convert('RGB');v.thumbnail((370,310));M.paste(v,(370*j,330*i+20));dr.text((370*j+4,330*i+4),mode+' '+view+' '+k,fill='black')
M.save(E/'common-vs-prior1200.jpg',quality=93);(E/'common-visible1200.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print(rows)
