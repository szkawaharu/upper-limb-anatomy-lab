from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np,json,hashlib,sys
W=Path('recovery1229-0300');name=sys.argv[1] if len(sys.argv)>1 else 'local-visible';P=W/name;baseline='all-replay' if 'isolated' in name else 'all'
views=['front-close','front-oblique']+(['posterior-neck']if baseline=='all' else [])
def load(v,m,p):return np.array(Image.open(P/f'{v}-{m}-{p}.png').convert('RGBA'))
def color(x,k):
 r,g,b=x[:,:,:3].astype(float).transpose(2,0,1)
 if k=='lat':return (b>g*1.25)&(b>r*1.45)&(b>65)
 if k=='pec':return (r>g*1.45)&(b>g*1.45)&(r>65)&(b>65)&(abs(r-b)<np.maximum(r,b)*.55)
 raise ValueError(k)
res={'scope':'Independent decoded pixel comparison, exact ordinary and diagnostic color images. Not anatomical or physical-device acceptance.','zipSHA':hashlib.sha256((W/(name+'.zip')).read_bytes()).hexdigest(),'receiptSHA':hashlib.sha256((P/'receipt.json').read_bytes()).hexdigest(),'rows':[]}
sheet=Image.new('RGB',(1100,375*len(views)),(20,25,30));d=ImageDraw.Draw(sheet)
for n,v in enumerate(views):
 row={'view':v}
 for p in ['ordinary','shoulder','chest']:
  a=load(v,baseline,p);b=load(v,'all-plus',p);dif=(a!=b).any(2);q={'pixelsChanged':int(dif.sum()),'maxChannelDelta':int(abs(a.astype(int)-b.astype(int)).max()),'dimensions':list(a.shape[:2][::-1])}
  if dif.any():
   ys,xs=np.where(dif);q['boxXYXY']=[int(xs.min()),int(ys.min()),int(xs.max()),int(ys.max())]
  if p in ['shoulder','chest']:
   k='lat' if p=='shoulder' else 'pec';aa=color(a,k);bb=color(b,k);q['visiblePixels']=[int(aa.sum()),int(bb.sum())]
   if v=='front-oblique':
    x0,x1,y0,y1=(175,255,140,380) if k=='lat' else (205,283,150,400);q['targetROI']=[int(aa[y0:y1,x0:x1].sum()),int(bb[y0:y1,x0:x1].sum())];q['roiChanged']=int(dif[y0:y1,x0:x1].sum())
  row[p]=q
  if p=='ordinary':
   ret=load(v,'all-return',p);assert np.array_equal(a,ret);row['baselineReturnExact']=True
   for i,(im,label)in enumerate([(a,'Original matched'),(b,'Candidate'),(np.where(dif[:,:,None],np.array([255,50,40,255]),a//3).astype('uint8'),'Changed pixels')]):
    img=Image.fromarray(im).convert('RGB');img.thumbnail((360,345));sheet.paste(img,(i*365,n*375+20));d.text((i*365+4,n*375+2),v+' '+label,fill='white')
 res['rows'].append(row)
(W/(name+'-review.json')).write_text(json.dumps(res,indent=2));sheet.save(W/(name+'-review.jpg'),quality=91)
print(json.dumps(res,indent=2))
