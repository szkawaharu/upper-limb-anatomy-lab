"""Verify actual WebKit diagnostic pass raw hashes and unchanged ordinary
render return. Decode exact flat structure IDs, count matched beige pixels
and identify adjacent individual muscles. Pixel diagnostic only, not a
medical or physical-device claim."""
from pathlib import Path
import json,hashlib,numpy as np,gzip
from scipy.ndimage import label,binary_dilation
from PIL import Image,ImageDraw
G=Path('../grid0130');P=G/'visible-structure-actual';H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'));assert r['complete'] and len(r['frames'])==26 and not r['errors'];w=json.load(open(P/'watchdog.json'));assert w['state']=='renderer-exited-zero'
prior=json.load(open('../grid0100/C-actual/receipt.json'));assert prior['complete'];legend=r['legend'];assert len(legend)==len(set(tuple(a)for a in legend.values()))
names=list(legend);rgb=np.array([legend[k]for k in names],'u4');codes=(rgb[:,0]<<16)|(rgb[:,1]<<8)|rgb[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)};rows=[];images={}
for f in r['frames']:
 im=np.asarray(Image.open(P/(f['name']+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==f['capture']['sha'];assert f['fullPose']['elev']==135 and f['fullPose']['plane']==90 and len(f['visible'])==17 and f['capture']['err']==0 and not f['capture']['webgl2'] and not f['capture']['software'];assert f['guard']==(f['mode']!='stock') and len(f['draws'])==(4 if f['guard']else 0)
 images[f['name']]=im
for mode in ['stock','pose-135']:
 assert np.array_equal(images['visible-0-'+mode+'-normal'],images['visible-0-'+mode+'-return'])
for yaw,i in [(45,8),(0,11)]:
 a=images[f'visible-{yaw}-pose-135-normal'];b=np.asarray(Image.open(Path('../grid0100/C-actual')/f'trap-compare-{i}.png').convert('RGBA'));assert H(b[::-1].tobytes())==prior['frames'][i]['capture']['sha'];print('prior exact',yaw,np.array_equal(a,b),'changed pixels',int(np.any(a!=b,axis=2).sum()))
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
mont=Image.new('RGB',(365*4,340*6),'white');draw=ImageDraw.Draw(mont)
for vi,yaw in enumerate([0,45,90,135,225,315]):
 for j,mode in enumerate(['stock','pose-135']):
  p=f'visible-{yaw}-{mode}';normal=images[p+'-normal'];ident=images[p+'-identifier'];a=ident[:,:,:3].astype('u4');code=(a[:,:,0]<<16)|(a[:,:,1]<<8)|a[:,:,2];lab=lut[code];actualBeige=beige(normal);counts={k:int((lab==ix[k]).sum())for k in names}
  boneKeys=[k for k in names if k.startswith('bone:right:') and any(k.endswith(':'+x) for x in ['clavicle','scapula','humerus'])]
  rec=dict(yaw=yaw,mode=mode,exactIdPixels=int((lab>=0).sum()),beigePixels=int(actualBeige.sum()),visibleRightBones={k:counts[k]for k in boneKeys},matchedRightBoneBeige={k:int(((lab==ix[k])&actualBeige).sum())for k in boneKeys},components=[])
  for k in boneKeys:
   lm,n=label((lab==ix[k])&actualBeige)
   for i in range(1,n+1):
    ma=lm==i;cnt=int(ma.sum())
    if cnt<100:continue
    y,x=np.where(ma);ring=binary_dilation(ma,iterations=4)&~ma
    adj={names[id]:int((ring&(lab==id)).sum())for id in np.unique(lab[ring])if id>=0 and names[id].startswith('muscle:')}
    rec['components'].append(dict(bone=k,pixels=cnt,bbox=[int(x.min()),int(y.min()),int(x.max()),int(y.max())],adjacentMuscles=dict(sorted(adj.items(),key=lambda z:-z[1]))))
  rows.append(rec);print(yaw,mode,rec['visibleRightBones'],rec['matchedRightBoneBeige'],flush=True)
  for k,z in enumerate([normal,ident]):
   img=Image.fromarray(z[:,:,:3]);img.thumbnail((360,315));mont.paste(img,((j*2+k)*365,vi*340+20));draw.text(((j*2+k)*365+4,vi*340+4),f'{yaw} {mode} '+['actual','structure IDs'][k],fill='black')
mont.save(G/'visible-structure-montage0130.jpg',quality=91)
(G/'visible-structure-proof0130.json').write_text(json.dumps(dict(scope=__doc__,frames=len(r['frames']),allHashVerified=True,returnNormalExact=True,legendCount=len(legend),rows=rows,releaseReady=False),indent=2))
(G/'visible-structure-receipt0130.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0))
