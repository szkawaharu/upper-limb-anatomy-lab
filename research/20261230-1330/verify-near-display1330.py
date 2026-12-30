"""Independent WebKit PNG/readback proof for two endpoint builds.
Same-body pixel differences are diagnostics, not clinical acceptance."""
from pathlib import Path
import json,hashlib,gzip,numpy as np
from PIL import Image,ImageDraw
D=Path('work1330');O=D/'results';H=lambda b:hashlib.sha256(b).hexdigest();records={};frames={};imgs={};manifest=json.load(open(O/'near-display-recovery1330.json'))
for tag,artifact in [('registry',18212906000),('near',18210789523)]:
 p=D/f'{tag}-actual';r=json.load(open(p/'receipt.json'));assert r['complete']and not r['errors']and not r['releaseReady'] and len(r['frames'])==18 and len(r['uploads'])==4
 for u in r['uploads']:assert u['actualPosition']==u['vSHA']and u['actualIndex']==u['fSHA']and u['indexExact']
 if tag=='near':
  for row in manifest['rows']:
   u=next(x for x in r['uploads']if x['angle']==.25 and x['mode']==row['mode']);assert u['actualPosition']==row['candidateSHA']
 def get(name,x):
  a=np.array(Image.open(p/name).convert('RGBA'));assert H(a[::-1].tobytes())==x['capture']['sha'];return a
 for i,f in enumerate(r['frames']):
  k=(tag,f['angle'],f['view'],f['mode']);a=get(f"{f['angle']}-{f['view']}-{f['mode']}-{i}.png",f['r']);assert len(f['r']['visible'])==17 and f['r']['guard'];frames[k]=(a,f['r']);imgs[k]=Image.fromarray(a[:,:,:3])
 for f in r['returns']:
  a=get(f"return-lateral-{f['mode']}.png",f['r']);assert np.array_equal(a,frames[(tag,0,'lateral',f['mode'])][0])
 for g in r['guards']:
  a=get(f"guard-{g['angle']:g}-{g['plane']:g}.png",g['a']);b=get(f"stock-{g['angle']:g}-{g['plane']:g}.png",g['b']);assert np.array_equal(a,b)
 records[tag]={'artifact':artifact,'zipSHA':H((D/f'{tag}-actual.zip').read_bytes()),'pngVerified':24,'nativeUploadsVerified':4,'returns':2,'guards':2,'timingMs':[f['r']['capture']['finish']for f in r['frames']],'receipt':r}
views=['lateral','oblique','oblique315'];names=['stock','fixed','slide'];rows=[]
def beige(a):
 R,G,B=a[:,:,:3].astype(float).transpose(2,0,1);return(R>115)&(G>100)&(B>75)&(R>G)&(G>B)&(R-G<60)&(G-B<60)&(R/np.maximum(B,1)<1.8)
for view in views:
 for a in [0,.25]:
  stock,ref=frames['near',a,view,'stock']
  for mode in names:
   now,r=frames['near',a,view,mode];old,oldr=frames['registry',a,view,mode];assert r['bones']==ref['bones']and r['fullPose']==ref['fullPose']and r['camera']==ref['camera'];assert r['bones']==oldr['bones']and r['fullPose']==oldr['fullPose']and r['camera']==oldr['camera']
   b0,b1=beige(old),beige(now);rows.append({'angle':a,'view':view,'mode':mode,'changedPixelsVsPreNear':int(np.any(now!=old,axis=2).sum()),'changedGT8VsPreNear':int((np.max(abs(now.astype(int)-old.astype(int)),2)>8).sum()),'newBeigeVsPreNear':int((b1&~b0).sum()),'newBeigeVsStock':int((b1&~beige(stock)).sum()),'renderMs':r['capture']['finish']})
cw=260;ch=380;out=Image.new('RGB',(cw*6,ch*3),(26,28,30));dr=ImageDraw.Draw(out)
for j,view in enumerate(views):
 for i,(a,mode)in enumerate([(a,mode)for a in [0,.25]for mode in names]):
  im=imgs['near',a,view,mode].copy();im.thumbnail((cw,ch-25));out.paste(im,(i*cw+(cw-im.width)//2,j*ch+25));dr.text((i*cw+5,j*ch+5),f'{a:g} | {view} | {mode}',fill='white')
out.save(O/'near-actual-montage1330.jpg',quality=93)
res={'scope':__doc__,'records':{k:{a:b for a,b in v.items()if a!='receipt'}for k,v in records.items()},'rows':rows,'releaseReady':False}
(O/'near-actual-proof1330.json').write_text(json.dumps(res,indent=2));(O/'near-actual-receipts1330.json.gz').write_bytes(gzip.compress(json.dumps({k:v['receipt']for k,v in records.items()},separators=(',',':')).encode(),mtime=0));print(json.dumps(res,indent=2))
