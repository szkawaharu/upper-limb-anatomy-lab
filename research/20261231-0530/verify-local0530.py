"""Independent actual WebKit raw RGBA, exact previous baseline pixels, same
rig/visible/body/camera, exact index/position upload, repeats/fallback.
Static research comparison only, not device or release approval."""
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np,json,gzip,hashlib
D=Path('work0530');O=D/'results';R=D/'actual-local';H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(R/'receipt.json'));m=json.load(open(D/'render-payload/local-manifest0530.json'));prior=json.load(gzip.open('work0500/results/actual-moving0500-receipt.json.gz'))
assert r['complete']and not r['errors']and not r['releaseReady']and len(r['frames'])==15;imgs=[]
for i,f in enumerate(r['frames']):
 im=np.array(Image.open(R/f'trap-compare-{i}.png').convert('RGBA'));assert im.shape==(620,740,4)and H(im[::-1].tobytes())==f['capture']['sha']and f['capture']['err']==0 and len(f['visible'])==17;imgs.append(im)
 if i<10:
  for k in ('camera','fullPose','bones','visible'):assert f[k]==r['frames'][(i//2)*2][k],(i,k)
 for x in f['draws']:
  q=next(z for z in m['rows'] if z['kind']==x['kind']and z['angle']==x['angle']and f['mode']in z['modes']);assert x['faces']==3*q['faces']
assert len(r['uploads'])==len(m['rows'])==16
for u in r['uploads']:
 q=next(x for x in m['rows']if x['kind']==u['kind']and x['angle']==u['angle']and x['modes']==u['modes']);assert q['positionSHA']==u['positionSHA']and q['facesSHA']==u['indexSHA']and q['vertices']==u['vertices']and q['faces']==u['faces']and u['indexExact']
for i,j in ((0,2),(2,5),(4,8),(6,11),(8,14),(10,0),(11,6),(14,18)):
 assert r['frames'][i]['capture']['sha']==prior['frames'][j]['capture']['sha'],(i,j)
for i,j in ((5,12),(13,14)):
 assert np.array_equal(imgs[i],imgs[j]);assert all(r['frames'][i][k]==r['frames'][j][k]for k in ('camera','fullPose','bones','visible'))
def fg(im):
 bg=im[30,700,:3].astype(int);return np.any(np.abs(im[:,:,:3].astype(int)-bg)>4,axis=2)
rows=[]
for i in range(0,10,2):
 f=r['frames'][i+1];x=imgs[i];y=imgs[i+1];mask=fg(x);my=fg(y);row={'angle':f['angle'],'yaw':f['yaw'],'changedPixels':int(np.any(x!=y,2).sum()),'foregroundDifference':int((mask!=my).sum()),'foregroundAdded':int((my&~mask).sum()),'foregroundRemoved':int((mask&~my).sum()),'jsMs':f['capture']['js'],'finishMs':f['capture']['finish']};rows.append(row);print(row,flush=True)
out={'scope':__doc__,'rawFrames':len(imgs),'priorHashesEightExact':True,'repeatFallbackExact':True,'uploads':r['uploads'],'rows':rows,'localTag':m['localTag'],'releaseReady':False}
(O/'actual-local0530-proof.json').write_text(json.dumps(out,indent=2));(O/'actual-local0530-receipt.json.gz').write_bytes(gzip.compress((R/'receipt.json').read_bytes(),mtime=0))
mont=Image.new('RGB',(960,1100),'white');dr=ImageDraw.Draw(mont)
for j,i in enumerate(range(0,10,2)):
 for off,k in enumerate((i,i+1)):
  f=r['frames'][k];im=Image.fromarray(imgs[k]).convert('RGB').crop((170,50,590,370));im.thumbnail((310,192));x=off*320;y=j*220;mont.paste(im,(x+(310-im.width)//2,y+22));dr.text((x+8,y+4),f"{f['angle']} deg yaw {f['yaw']} | {f['mode']}",fill='black')
 x=640;y=j*220;diff=np.any(imgs[i]!=imgs[i+1],axis=2);im=Image.fromarray(np.where(diff[:,:,None],np.array([255,70,20]),imgs[i][:,:,:3]//3).astype(np.uint8)).crop((170,50,590,370));im.thumbnail((310,192));mont.paste(im,(x+(310-im.width)//2,y+22));dr.text((x+8,y+4),'changed pixels',fill='black')
mont.save(O/'actual-local0530-crop.jpg',quality=90)
