"""Independent comparison of actual prior CI images, not a geometry or physical-device pass."""
import hashlib, json, zipfile, sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import label
P=Path(sys.argv[1]);OUT=Path(sys.argv[2]);OUT.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
raw=P.read_bytes();assert H(raw)=='d8d10a1a080668f96f4611faf8d5fcc69dec6f884d38369f2578f37be4cb98f3'
with zipfile.ZipFile(P)as z:
 def get(n):
  choices=[x for x in z.namelist()if x.rsplit('/',1)[-1]==n];assert len(choices)==1,n
  return z.read(choices[0])
 import io
 receipt=get('receipt.json');r=json.loads(receipt);assert r['complete']and not r['errors']
 rows=[];out=Image.new('RGB',(1280,1000),'white');d=ImageDraw.Draw(out)
 def mag(a):
  rr,g,b=a.astype(np.int16).transpose(2,0,1);return (rr>1.5*g)&(b>1.5*g)&(rr>65)&(b>65)&(abs(rr-b)<.55*np.maximum(rr,b))
 def extent(a):
  y,x=np.where(a);return {'pixels':int(a.sum()),'xmin':int(x.min()),'xmax':int(x.max()),'ymin':int(y.min()),'ymax':int(y.max())}
 def diff(a,b):return int(np.any(a!=b,axis=2).sum())
 def diag(a,b,ma,mb):
  return dict(before=extent(ma),after=extent(mb),removed=int((ma&~mb).sum()),added=int((mb&~ma).sum()),unchanged=int((ma&mb).sum()),normalChangedInUnion=int((np.any(a!=b,axis=2)&(ma|mb)).sum()))
 def boneish(a):
  r,g,b=a.astype(float).transpose(2,0,1);return (r>g*1.025)&(r<g*1.45)&(g>72)&(b<g*.98)&(b>g*.64)&(r<240)
 tags=['ordinary','stock','topo','stock-shoulder','topo-shoulder','stock-chest','topo-chest','stock-return','ordinary-return']
 for i,frame in enumerate(sorted(r['frames'],key=lambda f:f['elev'])):
  e=frame['elev'];imgs={};hashes={}
  for k in tags:
   b=get(f'{e}-{k}.png');im=Image.open(io.BytesIO(b)).convert('RGB');im.load();imgs[k]=np.array(im);hashes[k]=H(b)
  assert diff(imgs['ordinary'],imgs['ordinary-return'])==0 and diff(imgs['stock'],imgs['stock-return'])==0
  a,b=imgs['stock'],imgs['topo'];S,T=mag(imgs['stock-shoulder']),mag(imgs['topo-shoulder']);C,D=mag(imgs['stock-chest']),mag(imgs['topo-chest'])
  x=diag(a,b,S,T);y=diag(a,b,C,D)
  yy,xx=np.where(C|D);margin=int(.018*a.shape[0]);xc0=max(0,int(xx.min())-margin);xc1=min(a.shape[1],int(xx.max())+margin);yc0=max(0,int(yy.min())-margin);yc1=min(a.shape[0],int(yy.max())+margin)
  roi=np.zeros(a.shape[:2],bool);roi[yc0:yc1,xc0:xc1]=True
  bone0=boneish(a)&boneish(imgs['stock-chest'])&roi;bone1=boneish(b)&boneish(imgs['topo-chest'])&roi
  y['skeletalColorProxyInRect']={'rect':[xc0,yc0,xc1,yc1],'before':int(bone0.sum()),'after':int(bone1.sum()),'removed':int((bone0&~bone1).sum()),'added':int((bone1&~bone0).sum()),'warning':'Color and a rectangle do not establish bone identity or complete anatomy.'}
  delta=np.any(a!=b,axis=2);L,n=label(delta);cc=np.bincount(L.ravel());cc[0]=0
  row={'elev':e,'sameBody':len(frame['prep']['visible'])==17,'stockReturnDiff':diff(a,imgs['stock-return']),'ordinaryReturnDiff':diff(imgs['ordinary'],imgs['ordinary-return']),'normalChanged':int(delta.sum()),'largestChangedComponents':sorted(cc.tolist(),reverse=True)[:10],'shoulderPosterior':x,'chestAbdominal':y,'pngSha256':hashes,'sourceUploads':frame['local']}
  rows.append(row);print(json.dumps({k:v for k,v in row.items()if k not in ['pngSha256','sourceUploads']},ensure_ascii=False),flush=True)
  for j,(k,mask) in enumerate([('stock-shoulder',S|T),('topo-shoulder',S|T),('stock-chest',C|D),('topo-chest',C|D)]):
   yy,xx=np.where(mask);m=int(.018*a.shape[0]);im=Image.fromarray(imgs[k]).crop((max(0,int(xx.min())-m),max(0,int(yy.min())-m),min(a.shape[1],int(xx.max())+m),min(a.shape[0],int(yy.max())+m)));im.thumbnail((310,460));x0=j*320;y0=i*500;out.paste(im,(x0+(310-im.width)//2,y0+24));d.text((x0+5,y0+6),f'{e} {k}',fill='black')
 out.save(OUT/'topology-review.jpg',quality=95)
 (OUT/'independent.json').write_text(json.dumps({'scope':__doc__,'sourceZipSha256':H(raw),'receiptSHA256':H(receipt),'rows':rows,'complete':len(rows)==2,'releaseReady':False},indent=2))
