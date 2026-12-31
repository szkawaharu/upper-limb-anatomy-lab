"""Verify ordinary native WebKit same-body raw PNG hashes, exact
geometry uploads, identical posed rig/camera/visibility. Compare flat
anatomical ID masks of raw vs LOD and prior stock; timing diagnostic
only (not physical devices)."""
from pathlib import Path
import json,hashlib,numpy as np,gzip,sys
from PIL import Image,ImageDraw
from scipy.ndimage import binary_dilation
G=Path('../grid0230');P=Path(sys.argv[1]);Q=Path(sys.argv[2]);phase=sys.argv[3];R=Path('research/20270101-0230');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'));w=json.load(open(P/'watchdog.json'));assert r['complete'] and len(r['frames'])==(51 if phase=='neutral'else 39)and not r['errors']and w['state']=='renderer-exited-zero'
m=json.load(open(Q/'manifest.json'));expected=json.load(open(R/('lower-neutral-payload-manifest0230.json'if phase=='neutral'else 'lower-high-payload-manifest0230.json')));assert m==expected;n=json.load(open(P/'normal-proof-lower-lod0230.json'));assert len(n['rows'])==len(m['rows']);legend=r['legend'];assert len(legend)==len(set(tuple(x)for x in legend.values()))
names=list(legend);rgb=np.array([legend[k]for k in names],'u4');codes=(rgb[:,0]<<16)|(rgb[:,1]<<8)|rgb[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)};frames={f['name']:f for f in r['frames']}
a0=0 if phase=='neutral'else 135;modes=['stock','raw0','lod0']if phase=='neutral'else ['stock135','raw135','lod135'];yaws=[0,45,90,135,180,225,270,315]if phase=='neutral'else [45,90,135,180,225,315];first=yaws[0]
def img(f):
 x=frames[f];im=np.asarray(Image.open(P/(f+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==x['capture']['sha'];return im
for x in r['frames']:
 f=x['name'];im=img(f);mode=x['mode'];assert x['fullPose']['elev']==a0 and x['fullPose']['plane']==90 and len(x['visible'])==17 and x['capture']['err']==0 and not x['capture']['webgl2'] and not x['capture']['software'];assert x['guard']==(phase=='high'or mode!='stock');assert len(x['draws'])==(4 if phase=='high'and mode=='stock135' else 5 if phase=='high' else 0 if mode=='stock' else 1)
for mode in modes:
 assert np.array_equal(img(f'visible-{first}-{mode}-normal'),img(f'visible-{first}-{mode}-return'))
def mask(a):
 z=a[:,:,:3].astype('u4');return lut[(z[:,:,0]<<16)|(z[:,:,1]<<8)|z[:,:,2]]
key='muscle:right:v59TrapLower';assert key in ix;kl=ix[key];bonekeys=[k for k in names if k.startswith('bone:')];rows=[];mont=Image.new('RGB',(250*4,320*len(yaws)),'white');draw=ImageDraw.Draw(mont)
for j,y in enumerate(yaws):
 ims={mode:img(f'visible-{y}-{mode}-normal')for mode in modes};ids={mode:mask(img(f'visible-{y}-{mode}-identifier'))for mode in modes}
 for pass0 in ['normal','identifier']:
  f0=[frames[f'visible-{y}-{mode}-{pass0}']for mode in modes];assert all(x['camera']==f0[0]['camera'] and x['bones']==f0[0]['bones'] and x['fullPose']==f0[0]['fullPose']and x['visible']==f0[0]['visible'] for x in f0)
 s,r0,l=modes;A=ids[r0]==kl;B=ids[l]==kl;S=ids[s]==kl;union=A|B;diff=A^B;pix=ims[r0][:,:,:3].astype('i2')-ims[l][:,:,:3].astype('i2');pd=np.max(abs(pix),axis=2);bones={}
 for k in bonekeys:
  a=ids[r0]==ix[k];b=ids[l]==ix[k];d1=int((a&~b).sum());d2=int((~a&b).sum())
  if d1 or d2:bones[k]=dict(raw=int(a.sum()),lod=int(b.sum()),removed=d1,added=d2)
 row=dict(yaw=y,stockVisibleLowerPixels=int(S.sum()),rawVisibleLowerPixels=int(A.sum()),lodVisibleLowerPixels=int(B.sum()),rawLodLowerMaskIntersection=int((A&B).sum()),rawLodLowerMaskUnion=int(union.sum()),rawLodLowerMaskIoU=float((A&B).sum()/union.sum())if union.any()else None,rawLodLowerAdded=int((B&~A).sum()),rawLodLowerRemoved=int((A&~B).sum()),stockRawLowerChanged=int((A^S).sum()),rawLodChangedNormalPixels=int((pd>0).sum()),rawLodChangedOutsideOnePixelLowerBand=int(((pd>0)&~binary_dilation(union,iterations=1)).sum()),rawLodMeanAbsRGB=float(abs(pix).mean()),boneIDChanges=bones,timing={mode:{k:frames[f'visible-{y}-{mode}-normal']['capture'][k]for k in ['js','finish']}for mode in modes})
 rows.append(row);print({k:v for k,v in row.items()if k!='boneIDChanges'},flush=True)
 delta=ims[l][:,:,:3].copy();delta[A&~B]=[255,75,60];delta[B&~A]=[50,255,90]
 for i,(name,x) in enumerate([(s,ims[s]),(r0,ims[r0]),(l,ims[l]),('raw/LOD identity delta',delta)]):
  im=Image.fromarray(x[:,:,:3]);im.thumbnail((245,293));mont.paste(im,(250*i,320*j+24));draw.text((250*i+5,320*j+5),f'{y} {name}',fill='black')
mont.save(G/(f'lower-{phase}-visual-montage0230.jpg'),quality=88)
proof=dict(scope=__doc__,phase=phase,frames=len(r['frames']),allRawHashVerified=True,rawAndLodExactPayload=True,returnNormalExact=True,normalRows=len(n['rows']),legendCount=len(legend),rows=rows,releaseReady=False)
(G/(f'lower-{phase}-visual-proof0230.json')).write_text(json.dumps(proof,indent=2));(G/(f'lower-{phase}-visual-receipt0230.json.gz')).write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0))
