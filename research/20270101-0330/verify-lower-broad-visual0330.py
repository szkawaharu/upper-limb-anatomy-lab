"""Ordinary WebKit verified whole-body raw-vs-stock lower trapezius display comparison. IDs record visible geometry; not clinical, real-device or release gate."""
from pathlib import Path
import json,hashlib,numpy as np,gzip
from PIL import Image,ImageDraw
G=Path('../grid0330');P=Path('../grid0300/lower-broad-actual-ci');Q=Path('../grid0300/lower-broad-visual-payload');R=Path('research/20270101-0300');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'));w=json.load(open(P/'watchdog.json'));assert r['complete'] and len(r['frames'])==40 and not r['errors'] and w['state']=='renderer-exited-zero'
m=json.load(open(Q/'manifest.json'));expected=json.load(open(R/'lower-broad-payload-manifest0300.json'));assert m==expected
n=json.load(open(P/'normal-proof-lower-broad0330.json'));assert len(n['rows'])==len(m['rows'])==4
legend=r['legend'];assert len(legend)==len(set(tuple(x)for x in legend.values()));names=list(legend);rgb=np.array([legend[k]for k in names],'u4');codes=(rgb[:,0]<<16)|(rgb[:,1]<<8)|rgb[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)};frames={f['name']:f for f in r['frames']}
def img(f):
 x=frames[f];im=np.asarray(Image.open(P/(f+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==x['capture']['sha'];return im
for x in r['frames']:
 im=img(x['name']);mode=x['mode'];assert x['fullPose']['elev']==x['angle'] and x['fullPose']['plane']==90 and len(x['visible'])==17 and x['capture']['err']==0 and not x['capture']['webgl2'] and not x['capture']['software'];assert x['guard']==(mode!='stock');assert len(x['draws'])==(0 if mode=='stock' else 1)
def mask(a):
 z=a[:,:,:3].astype('u4');return lut[(z[:,:,0]<<16)|(z[:,:,1]<<8)|z[:,:,2]]
key='muscle:right:v59TrapLower';kl=ix[key];bonekeys=[k for k in names if k.startswith('bone:')];rows=[]
for angle in [30,60,90,171]:
 modes=['stock','raw'+str(angle)]
 mont=Image.new('RGB',(740*3,620*2+44),'white');draw=ImageDraw.Draw(mont)
 for mode in modes:
  assert np.array_equal(img(f'visible-{angle}-0-{mode}-normal'),img(f'visible-{angle}-0-{mode}-return'))
 for j,y in enumerate([0,315]):
  ims={mode:img(f'visible-{angle}-{y}-{mode}-normal')for mode in modes};ids={mode:mask(img(f'visible-{angle}-{y}-{mode}-identifier'))for mode in modes}
  for ps in ['normal','identifier']:
   f0=[frames[f'visible-{angle}-{y}-{mode}-{ps}']for mode in modes];assert all(x['camera']==f0[0]['camera'] and x['bones']==f0[0]['bones'] and x['fullPose']==f0[0]['fullPose'] and x['visible']==f0[0]['visible'] for x in f0)
  s,t=modes;A=ids[s]==kl;B=ids[t]==kl;union=A|B;bones={}
  for k in bonekeys:
   a=ids[s]==ix[k];b=ids[t]==ix[k];d1=int((a&~b).sum());d2=int((~a&b).sum())
   if d1 or d2:bones[k]=dict(stock=int(a.sum()),raw=int(b.sum()),removed=d1,added=d2)
  row=dict(angle=angle,yaw=y,stockVisibleLowerPixels=int(A.sum()),rawVisibleLowerPixels=int(B.sum()),intersection=int((A&B).sum()),union=int(union.sum()),iou=float((A&B).sum()/union.sum())if union.any()else None,lowerRemoved=int((A&~B).sum()),lowerAdded=int((B&~A).sum()),boneIDChanges=bones,timing={mode:{k:frames[f'visible-{angle}-{y}-{mode}-normal']['capture'][k]for k in ['js','finish']}for mode in modes})
  rows.append(row);print({k:v for k,v in row.items()if k!='boneIDChanges'},flush=True)
  delta=ims[t][:,:,:3].copy();delta[A&~B]=[255,75,60];delta[B&~A]=[50,255,90]
  for i,(name,x) in enumerate([(s,ims[s]),(t,ims[t]),('stock/raw ID delta',delta)]):
   mont.paste(Image.fromarray(x[:,:,:3]),(740*i,(620+22)*j+22));draw.text((740*i+5,(620+22)*j+3),f'{angle} deg yaw {y} {name}',fill='black')
 mont.save(G/f'lower-broad-{angle}-visual-montage0330.jpg',quality=90)
proof=dict(scope=__doc__,frames=len(r['frames']),allRawHashVerified=True,exactPayload=True,returnNormalExact=True,normalRows=len(n['rows']),legendCount=len(legend),rows=rows,releaseReady=False)
(G/'lower-broad-visual-proof0330.json').write_text(json.dumps(proof,indent=2));(G/'lower-broad-visual-receipt0330.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0))
