"""Original WebKit raw RGBA, identical camera/rig across modes, exact upload identity. Static 30/135 degree only, not actual phone or continuous validation."""
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np,json,gzip,hashlib
D=Path('work0500');O=D/'results';R=D/'actual-moving';H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(R/'receipt.json'));m=json.load(open(D/'render-payload/moving-manifest0500.json'))
p40=json.load(gzip.open('work0400/results/actual-shared0400-receipt.json.gz'));p43=json.load(gzip.open('work0430/results/actual-conform0430-receipt.json.gz'))
assert r['complete'] and not r['errors'] and not r['releaseReady'] and len(r['frames'])==19
imgs=[]
for i,f in enumerate(r['frames']):
 im=np.array(Image.open(R/f'trap-compare-{i}.png').convert('RGBA'));assert im.shape==(620,740,4) and H(im[::-1].tobytes())==f['capture']['sha'] and f['capture']['err']==0 and len(f['visible'])==17;imgs.append(im)
 if i<15:
  for k in ('camera','fullPose','bones','visible'): assert f[k]==r['frames'][(i//3)*3][k],(i,k)
 for x in f['draws']:
  q=next(z for z in m['rows']if z['kind']==x['kind']and z['angle']==x['angle']and f['mode']in z['modes']);assert x['faces']==3*q['faces']
assert len(r['uploads'])==len(m['rows'])==22
for u in r['uploads']:
 q=next(x for x in m['rows']if x['kind']==u['kind']and x['angle']==u['angle']and x['modes']==u['modes']);assert q['positionSHA']==u['positionSHA']and q['facesSHA']==u['indexSHA']and q['vertices']==u['vertices']and q['faces']==u['faces']and u['indexExact']
for i,j,p in ((0,0,p40),(3,3,p40),(6,6,p40),(9,9,p40),(1,2,p43),(4,6,p43)):
 assert r['frames'][i]['capture']['sha']==p['frames'][j]['capture']['sha'],(i,j)
for i,j in ((8,15),(6,16),(17,18)):
 assert np.array_equal(imgs[i],imgs[j]);assert all(r['frames'][i][k]==r['frames'][j][k]for k in ('camera','fullPose','bones','visible'))
def fg(im):
 bg=im[30,700,:3].astype(int);return np.any(np.abs(im[:,:,:3].astype(int)-bg)>4,axis=2)
rows=[]
for base in range(0,15,3):
 stock=imgs[base];prev=imgs[base+1]
 for i in range(base,base+3):
  f=r['frames'][i];mask=fg(imgs[i]);row={'angle':f['angle'],'yaw':f['yaw'],'mode':f['mode'],'changedVsStock':int(np.any(imgs[i]!=stock,2).sum()),'changedVsPrior':int(np.any(imgs[i]!=prev,2).sum()),'foregroundDifferenceVsPrior':int((mask!=fg(prev)).sum()),'jsMs':f['capture']['js'],'finishMs':f['capture']['finish']};rows.append(row);print(row,flush=True)
out={'scope':__doc__,'rows':rows,'rawFrames':len(imgs),'priorStockFourAndFiveTwoExact':True,'repeatFallbackExact':True,'uploads':r['uploads'],'releaseReady':False}
(O/'actual-moving0500-proof.json').write_text(json.dumps(out,indent=2));(O/'actual-moving0500-receipt.json.gz').write_bytes(gzip.compress((R/'receipt.json').read_bytes(),mtime=0))
mont=Image.new('RGB',(960,1100),'white');dr=ImageDraw.Draw(mont)
for j,base in enumerate(range(0,15,3)):
 for i in range(3):
  k=base+i;f=r['frames'][k];im=Image.fromarray(imgs[k]).convert('RGB').crop((170,50,590,370));im.thumbnail((310,192));x=i*320;y=j*220;mont.paste(im,(x+(310-im.width)//2,y+22));dr.text((x+8,y+4),f"{f['angle']} deg yaw {f['yaw']} | {f['mode']}",fill='black')
mont.save(O/'actual-moving0500-crop.jpg',quality=90)
