"""Independent actual ordinary WebKit prior-vs-shoulder-B comparison.
Verify exact raw/normal/rendered buffers and same camera/rigin all six
views. Flat identity counts distinguish actual clavicle/scapula pixels
from color-only proxies. No clinical/whole-range/physical claim."""
from pathlib import Path
import json,hashlib,numpy as np,gzip
from scipy.ndimage import label,binary_dilation
from PIL import Image,ImageDraw
G=Path('../grid0200');G0=Path('../grid0130');P=G/'shoulder-visual-actual';H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'));assert r['complete'] and len(r['frames'])==26 and not r['errors'];w=json.load(open(P/'watchdog.json'));assert w['state']=='renderer-exited-zero'
m=json.load(open(G/'shoulder-visual-ci-payload/manifest.json'));assert m==json.load(open(G0/'shoulder-visual-payload/manifest.json'));n=json.load(open(P/'normal-proof-shoulder0200.json'));assert len(n['rows'])==6
prior=json.load(open(G0/'visible-structure-actual/receipt.json'));assert prior['complete'];legend=r['legend'];assert len(legend)==len(set(tuple(a)for a in legend.values()))
names=list(legend);rgb=np.array([legend[k]for k in names],'u4');codes=(rgb[:,0]<<16)|(rgb[:,1]<<8)|rgb[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)};images={};frames={}
for f in r['frames']:
 im=np.asarray(Image.open(P/(f['name']+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==f['capture']['sha'];assert f['fullPose']['elev']==135 and f['fullPose']['plane']==90 and len(f['visible'])==17 and f['capture']['err']==0 and not f['capture']['webgl2'] and not f['capture']['software'];assert f['guard'] and len(f['draws'])==4
 images[f['name']]=im;frames[f['name']]=f
for mode in ['pose-135','new-135']:
 assert np.array_equal(images['visible-0-'+mode+'-normal'],images['visible-0-'+mode+'-return'])
for yaw in [0,45,90,135,225,315]:
 key=f'visible-{yaw}-pose-135-normal';A=images[key];B=np.asarray(Image.open(G0/'visible-structure-actual'/(key+'.png')).convert('RGBA'));assert H(B[::-1].tobytes())==next(x['capture']['sha']for x in prior['frames']if x['name']==key);assert np.array_equal(A,B),(yaw,'prior normal changed')
 for pass0 in ['normal','identifier']:
  a=frames[f'visible-{yaw}-pose-135-{pass0}'];b=frames[f'visible-{yaw}-new-135-{pass0}'];assert a['camera']==b['camera']and a['bones']==b['bones']and a['fullPose']==b['fullPose']
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
def mask(a):
 z=a[:,:,:3].astype('u4');code=(z[:,:,0]<<16)|(z[:,:,1]<<8)|z[:,:,2];return lut[code]
boneKeys=[k for k in names if k.startswith('bone:right:') and any(k.endswith(':'+x) for x in ['clavicle','scapula','humerus'])]
rows=[];mont=Image.new('RGB',(365*4,340*6),'white');draw=ImageDraw.Draw(mont)
for vi,yaw in enumerate([0,45,90,135,225,315]):
 A=images[f'visible-{yaw}-pose-135-normal'];B=images[f'visible-{yaw}-new-135-normal'];LA=mask(images[f'visible-{yaw}-pose-135-identifier']);LB=mask(images[f'visible-{yaw}-new-135-identifier']);df=np.max(np.abs(A[:,:,:3].astype(int)-B[:,:,:3].astype(int)),axis=2)
 bo={}
 for k in boneKeys:
  a=LA==ix[k];b=LB==ix[k];removed=a&~b;added=b&~a;bo[k]=dict(before=int(a.sum()),after=int(b.sum()),removed=int(removed.sum()),added=int(added.sum()),removedNowMiddle=int((removed&(LB==ix['muscle:right:v59TrapMiddle'])).sum()))
 cl=ix['bone:right:clavicle'];rm=(LA==cl)&(LB!=cl);ad=(LA!=cl)&(LB==cl);delta=B[:,:,:3].copy();delta[rm]=[50,255,100];delta[ad]=[255,60,60]
 row=dict(yaw=yaw,changedNormalPixels=int((df>0).sum()),maxChannelChange=int(df.max()),beigeBefore=int(beige(A).sum()),beigeAfter=int(beige(B).sum()),bones=bo);rows.append(row);print(row,flush=True)
 for j,im in enumerate([A[:,:,:3],B[:,:,:3],images[f'visible-{yaw}-new-135-identifier'][:,:,:3],delta]):
  im=Image.fromarray(im);im.thumbnail((360,315));mont.paste(im,(j*365,vi*340+20));draw.text((j*365+4,vi*340+4),f'{yaw} '+['prior normal','new normal','new IDs','clavicle delta'][j],fill='black')
mont.save(G/'shoulder-visual-actual-montage0200.jpg',quality=94)
(G/'shoulder-visual-actual-proof0200.json').write_text(json.dumps(dict(scope=__doc__,frames=len(r['frames']),allHashVerified=True,exactLocalPayload=True,returnNormalExact=True,priorNormalExactAll6=True,normalRows=len(n['rows']),legendCount=len(legend),rows=rows,releaseReady=False),indent=2));(G/'shoulder-visual-actual-receipt0200.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0))
