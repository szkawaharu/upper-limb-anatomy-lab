"""Verify native ordinary WebKit middle-trapezius visible-edge base vs guarded candidate actual
RGBA readbacks, identical rig/camera, independent actual upload normal
proofs and projected visible bone pixels. No anatomy or release claim."""
from pathlib import Path
import json,hashlib,numpy as np,sys
from PIL import Image,ImageDraw
P=Path(sys.argv[1]);T=Path(sys.argv[2]);H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'));m=json.load(open(T/'manifest.json'));w=json.load(open(P/'watchdog.json'))
assert r['complete']and len(r['frames'])==18 and not r['errors']and not r['releaseReady'] and w['state']=='renderer-exited-zero'
assert len(json.load(open(P/'normal-proof-middle-visible0600.json'))['rows'])==len(m['rows'])==6
legend=r['legend'];assert len(legend)==len(set(tuple(x)for x in legend.values()))
names=list(legend);rgb=np.array([legend[k]for k in names],'u4');codes=(rgb[:,0]<<16)|(rgb[:,1]<<8)|rgb[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)}
frames={f['name']:f for f in r['frames']};assert len(frames)==18
def img(n):
 a=np.asarray(Image.open(P/(n+'.png')).convert('RGBA'));assert H(a[::-1].tobytes())==frames[n]['capture']['sha'];return a
def ids(im,name):
 leg=r.get('legendByFrame',{}).get(name,legend);assert set(leg)==set(legend) and len(set(tuple(x) for x in leg.values()))==len(leg)
 pal=np.array([leg[k]for k in names],'u4');code=(pal[:,0]<<16)|(pal[:,1]<<8)|pal[:,2];lut=np.full(1<<24,-1,'i2');lut[code]=np.arange(len(names),dtype='i2')
 z=im[:,:,:3].astype('u4');return lut[(z[:,:,0]<<16)|(z[:,:,1]<<8)|z[:,:,2]]
for n,x in frames.items():
 img(n);assert x['fullPose']['elev']==135 and x['fullPose']['plane']==90 and len(x['visible'])==17 and x['capture']['err']==0 and not x['capture']['software']and not x['capture']['webgl2']and x['guard']and len(x['draws'])==5
modes=['base135','clear135'];yaws=[45,90,315,0];rows=[];mont=Image.new('RGB',(2*370,330*4),'white');draw=ImageDraw.Draw(mont)
for mode in modes:assert np.array_equal(img(f'visible-45-{mode}-normal'),img(f'visible-45-{mode}-return'))
for j,y in enumerate(yaws):
 nam=lambda mode,p:f'visible-{y}-{mode}-{p}';A,B=[img(nam(m,'normal'))for m in modes];a,b=[ids(img(nam(m,'identifier')),nam(m,'identifier'))for m in modes]
 for p in ['normal','identifier']:
  f,g=[frames[nam(m,p)]for m in modes];assert all(f[k]==g[k]for k in ['camera','bones','fullPose','visible'])
 bones={}
 for k in ['bone:right:humerus','bone:right:scapula','bone:right:clavicle']:
  x=a==ix[k];z=b==ix[k];bones[k]=dict(base=int(x.sum()),candidate=int(z.sum()),removed=int((x&~z).sum()),added=int((z&~x).sum()))
 delta=np.abs(A[:,:,:3].astype('i2')-B[:,:,:3].astype('i2'));rows.append(dict(yaw=y,bones=bones,changedNormalPixels=int((delta>0).any(2).sum()),maxChannelDifference=int(delta.max(initial=0))))
 for i,im in enumerate([A,B]):
  p=Image.fromarray(im[:,:,:3]);p.thumbnail((370,310));mont.paste(p,(i*370,j*330+20));draw.text((i*370+5,j*330+4),f'{y} {modes[i]}',fill='black')
 print(rows[-1],flush=True)
mont.save(P/'verified-middle-crease-montage0630.jpg',quality=90)
q=dict(scope=__doc__,frames=18,normalUploadRows=6,allRawHashVerified=True,exactReturn=True,pairedScenes=4,rows=rows,releaseReady=False)
(P/'verified-middle-crease-proof0630.json').write_text(json.dumps(q,indent=2))
