"""Identify actual visible interfaces between shoulder bones and adjacent
muscles using native WebKit ID pass(same 135° body). No inference of
anatomical obligation to cover bone. Antialiased unknown pixels ignored."""
import json,hashlib,numpy as np,sys
from pathlib import Path
from PIL import Image,ImageDraw
from scipy.ndimage import binary_dilation,label,distance_transform_edt
P=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(exist_ok=True,parents=True)
r=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest();names=list(r['legend']);palette=np.array([r['legend'][k]for k in names],'u4');codes=(palette[:,0]<<16)|(palette[:,1]<<8)|palette[:,2];assert len(np.unique(codes))==len(codes)
lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)};f={x['name']:x for x in r['frames']}
bones=['bone:right:humerus','bone:right:scapula','bone:right:clavicle'];mus=[k for k in names if k.startswith('muscle:right:')]
def img(name):
 a=np.asarray(Image.open(P/(name+'.png')).convert('RGBA'));assert H(a[::-1].tobytes())==f[name]['capture']['sha'];return a
def decode(a):
 v=a[:,:,:3].astype('u4');return lut[(v[:,:,0]<<16)|(v[:,:,1]<<8)|v[:,:,2]]
rows=[];mont=Image.new('RGB',(2*370,4*330),'white');dr=ImageDraw.Draw(mont)
colors=[[245,190,45],[45,220,190],[110,170,255]]
for i,y in enumerate([45,90,315,0]):
 a=img(f'visible-{y}-base135-identifier');v=decode(a);normal=img(f'visible-{y}-base135-normal');comp=[]
 assert np.array_equal(a,img(f'visible-{y}-clear135-identifier'))
 overlay=normal[:,:,:3].copy()
 for k,col in zip(bones,colors):
  b=v==ix[k];L,N=label(b);size=np.bincount(L.ravel());sizes=np.argsort(size[1:])[::-1]+1
  crows=[]
  for c in sizes[:6]:
   mask=L==c;pixels=int(mask.sum())
   if pixels<15:continue
   yy,xx=np.where(mask);ring=binary_dilation(mask,iterations=8)&~mask
   candidates=[]
   for m in mus:
    M=v==ix[m];n=int((ring&M).sum());near=int((binary_dilation(mask,iterations=2)&M).sum()); 
    if n:candidates.append(dict(muscle=m.split(':')[-1],ring8=n,ring2=near))
   candidates.sort(key=lambda x:-x['ring8'])
   crows.append(dict(pixels=pixels,bbox=[int(xx.min()),int(yy.min()),int(xx.max()),int(yy.max())],adjacent=candidates))
  ring=binary_dilation(b,iterations=8)&~b;adj=sorted([dict(muscle=m.split(':')[-1],ring8=int((ring&(v==ix[m])).sum()),ring2=int((binary_dilation(b,iterations=2)&(v==ix[m])).sum()))for m in mus if (ring&(v==ix[m])).any()],key=lambda x:-x['ring8'])
  comp.append(dict(bone=k,pixels=int(b.sum()),components=crows,adjacent=adj));overlay[b]=(overlay[b].astype(float)*.35+np.asarray(col)*.65).astype('u1')
 rows.append(dict(yaw=y,bones=comp))
 for j,a0 in enumerate([normal[:,:,:3],overlay]):
  im=Image.fromarray(a0);im.thumbnail((370,310));mont.paste(im,(j*370,i*330+20));dr.text((j*370+5,i*330+4),f'{y} '+('actual'if j==0 else 'ID bone mask'),fill='black')
mont.save(O/'shoulder-gap-boundary0600.jpg',quality=90)
out=dict(scope=__doc__,rows=rows,releaseReady=False);(O/'shoulder-gap-boundary0600.json').write_text(json.dumps(out,indent=2))
for row in rows:
 print('YAW',row['yaw'])
 for b in row['bones']:print(b['bone'],b['pixels'],b['adjacent'][:4],[(c['pixels'],c['bbox'],[x['muscle']for x in c['adjacent'][:2]])for c in b['components'][:3]])
