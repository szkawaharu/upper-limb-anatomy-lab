"""Ordinary WebKit readback, exact source/normal upload and comparable
171° stock vs corrected base vs new thoracic seam. This candidate passed 10 finite relative contact and point checks; not a continuous or clinical proof."""
from pathlib import Path
import json,hashlib,numpy as np,gzip
from PIL import Image,ImageDraw
G=Path('../grid0400');P=G/'lower-interguard2-actual-ci';Q=Path('../grid0330/lower-interguard2-visual-payload');R=Path('research/20270101-0330');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'));w=json.load(open(P/'watchdog.json'));assert r['complete'] and len(r['frames'])==21 and not r['errors'] and w['state']=='renderer-exited-zero'
assert json.load(open(Q/'manifest.json'))==json.load(open(R/'lower-interguard2-payload-manifest0330.json'))
assert len(json.load(open(P/'normal-proof-lower-visible-seam0330.json'))['rows'])==2
legend=r['legend'];assert len(legend)==len(set(tuple(x)for x in legend.values()));names=list(legend);rgb=np.array([legend[k]for k in names],'u4');codes=(rgb[:,0]<<16)|(rgb[:,1]<<8)|rgb[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)};frames={f['name']:f for f in r['frames']}
def img(f):
 im=np.asarray(Image.open(P/(f+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==frames[f]['capture']['sha'];return im
def ids(im):
 z=im[:,:,:3].astype('u4');return lut[(z[:,:,0]<<16)|(z[:,:,1]<<8)|z[:,:,2]]
modes=['stock','base171','seam171'];a=171;L=ix['muscle:right:v59TrapLower']
for n,x in frames.items():
 img(n);assert x['fullPose']['elev']==a and x['fullPose']['plane']==90 and len(x['visible'])==17 and x['capture']['err']==0 and not x['capture']['software'] and not x['capture']['webgl2'];assert x['guard']==(x['mode']!='stock');assert len(x['draws'])==(0 if x['mode']=='stock'else 1)
for m in modes:assert np.array_equal(img(f'visible-171-0-{m}-normal'),img(f'visible-171-0-{m}-return'))
rows=[];mont=Image.new('RGB',(740*4,642*3),'white');draw=ImageDraw.Draw(mont)
for j,y in enumerate([0,315,45]):
 n=lambda m,p:f'visible-171-{y}-{m}-{p}';ims={m:img(n(m,'normal'))for m in modes};ii={m:ids(img(n(m,'identifier')))for m in modes}
 for ps in ['normal','identifier']:
  a0=[frames[n(m,ps)]for m in modes];assert all(x['camera']==a0[0]['camera']and x['bones']==a0[0]['bones']and x['fullPose']==a0[0]['fullPose']and x['visible']==a0[0]['visible']for x in a0)
 s,b,c=[ii[m]for m in modes];A=b==L;B=c==L;bone={}
 for k in names:
  if not k.startswith('bone:'):continue
  o=b==ix[k];p=c==ix[k]
  if (o^p).any():bone[k]=dict(stock=int((s==ix[k]).sum()),base=int(o.sum()),seam=int(p.sum()),baseRemoved=int((o&~p).sum()),baseAdded=int((p&~o).sum()),removedNowLower=int((o&B).sum()),addedFromLower=int((p&A).sum()))
 changed=np.any(ims['base171'][:,:,:3]!=ims['seam171'][:,:,:3],axis=2)
 row=dict(yaw=y,baseLower=int(A.sum()),seamLower=int(B.sum()),lowerAdded=int((B&~A).sum()),lowerRemoved=int((A&~B).sum()),lowerIoU=float((A&B).sum()/(A|B).sum()),changedNormalPixels=int(changed.sum()),bones=bone);rows.append(row);print(row,flush=True)
 delta=ims['seam171'][:,:,:3].copy();delta[A&~B]=[255,75,60];delta[B&~A]=[50,255,90]
 for i,(label,im) in enumerate([(m,ims[m])for m in modes]+[('base/seam ID delta',delta)]):
  mont.paste(Image.fromarray(im[:,:,:3]),(i*740,j*642+22));draw.text((i*740+5,j*642+3),f'{y} {label}',fill='black')
mont.save(G/'lower-interguard2-visual-montage0400.jpg',quality=90)
proof=dict(scope=__doc__,frames=len(frames),allRawHashVerified=True,exactPayload=True,returnNormalExact=True,normalRows=2,rows=rows,releaseReady=False);(G/'lower-interguard2-visual-proof0400.json').write_text(json.dumps(proof,indent=2));(G/'lower-interguard2-visual-receipt0400.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0))
