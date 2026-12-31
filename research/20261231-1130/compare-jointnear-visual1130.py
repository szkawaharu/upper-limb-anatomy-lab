"""Matched actual same-body WebKit raw views, prior H8 versus new jointnear.
Count only eroded pale pixels matching separate bone-only actual render.
This is visual exposure proxy, not tissue segmentation, anatomy accuracy,
contact clearance, or physical-device acceptance."""
from pathlib import Path
import numpy as np,json,sys
from scipy.ndimage import binary_erosion
from PIL import Image,ImageDraw
REF,OLD,NEW,OUT=map(Path,sys.argv[1:5]);OUT.mkdir(exist_ok=True,parents=True)
for p in [OLD,NEW]:assert json.load(open(p/'actual-proof.json'))['rawFramesVerified']==14
a=json.load(open(OLD/'receipt.json'));b=json.load(open(NEW/'receipt.json'));r=json.load(open(REF/'receipt.json'))
for deck in [b]:
 for row in deck['altFrames']:
  old=next(x for x in a['altFrames']if x['mode']==row['mode']and x['view']==row['view'])
  for key in ['camera','fullPose','bones','visible']:assert row['r'][key]==old['r'][key]
  if row['mode']=='stock':assert row['r']['capture']['sha']==old['r']['capture']['sha']
 for row in deck['frames']:
  old=next(x for x in a['frames']if x['mode']==row['mode']and x['view']==row['view'])
  for key in ['camera','fullPose','bones','visible']:assert row['r'][key]==old['r'][key]
def im(p):return np.asarray(Image.open(p).convert('RGBA'))
def name(view,mode):
 return 'sequence-'+('0'if mode=='fixed'else'2')+'.png' if view=='lateral' else f'90-{view}-{mode}.png'
rows=[];canvas=Image.new('RGB',(5*296,3*270),'white');draw=ImageDraw.Draw(canvas)
for i,view in enumerate(['oblique','default315','lateral']):
 bone=im(REF/f'bone-{view}.png');stock=im(REF/f'stock-{view}.png');rgb=bone[:,:,:3].astype(int)
 pale=(rgb[:,:,0]>=rgb[:,:,1])&(rgb[:,:,1]>=rgb[:,:,2])&(rgb[:,:,0]>65)&(rgb[:,:,1]>45)&(rgb[:,:,0]-rgb[:,:,1]<45);mask=binary_erosion(pale,structure=np.ones((3,3),bool))
 if view=='oblique':roi=np.zeros_like(mask);roi[270:620,195:480]=True;mask&=roi
 elif view=='lateral':roi=np.zeros_like(mask);roi[260:620,190:500]=True;mask&=roi
 # Reference stock for two alternate views must be byte-identical to both runs.
 if view!='lateral':assert np.array_equal(stock,im(OLD/name(view,'stock')))and np.array_equal(stock,im(NEW/name(view,'stock')))
 base=mask&np.all(bone==stock,axis=2);A=[]
 for j,m in enumerate(['fixed','slide']):
  prev=im(OLD/name(view,m));new=im(NEW/name(view,m));assert prev.shape==new.shape==stock.shape
  p=mask&np.all(bone==prev,axis=2);q=mask&np.all(bone==new,axis=2);rows.append({'view':view,'mode':m,'stockPixels':int(base.sum()),'priorExposedBeyondStock':int((p&~base).sum()),'jointnearExposedBeyondStock':int((q&~base).sum()),'newComparedPrior':int((q&~p).sum()),'clearedComparedPrior':int((p&~q).sum()),'rawChangedPixels':int(np.any(prev!=new,axis=2).sum())});A.extend([prev,new])
 for j,(x,n) in enumerate(zip([stock]+A,['stock','prior fixed','joint fixed','prior sliding','joint sliding'])):
  img=Image.fromarray(x).convert('RGB');img.thumbnail((296,248));canvas.paste(img,(j*296,i*270+20));draw.text((j*296+4,i*270+3),view+' '+n,fill='black')
canvas.save(OUT/'jointnear-vs-prior1130.jpg',quality=93)
q={'scope':__doc__,'cameraRigAndStockMatched':True,'rows':rows,'releaseReady':False}
(OUT/'jointnear-visible1130.json').write_text(json.dumps(q,indent=2));print(rows)
