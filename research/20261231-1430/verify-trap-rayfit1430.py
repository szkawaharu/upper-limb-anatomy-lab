"""Independent 18 measured WebKit raw frames, same-body rig and camera,
source-ray alignment comparison. Visual proxy only."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-rayfit1430.json'));assert r['complete']and not r['errors']and len(r['frames'])==18 and len(n['rows'])==2
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and a.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle'] in [135,171]:assert x['bones']==m['rig'][str(x['angle'])]and x['guard']
 else:assert not x['guard']and not x['draws']
 frames.append(a)
assert np.array_equal(frames[2],frames[15])and np.array_equal(frames[16],frames[17])
M=Image.new('RGB',(3*340,5*310),'white');d=ImageDraw.Draw(M);C=Image.new('RGB',(3*340,2*280),'white');dc=ImageDraw.Draw(C);rows=[]
def beige(img):
 R,G,B=np.moveaxis(img[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
roi=(315,135,485,263)
for i,(a,yaw) in enumerate([(135,315),(171,315),(135,270),(171,270),(135,225)]):
 stock=frames[i*3];neighbor=frames[i*3+1];base=r['frames'][i*3]
 for j,name in enumerate(['stock','neighbor','rayfit']):
  q=r['frames'][i*3+j];im=frames[i*3+j];assert (q['angle'],q['yaw'],q['mode'])==(a,yaw,name)
  for k in ['camera','bones','fullPose','visible']:assert q[k]==base[k]
  assert len(q['draws'])==(0 if name=='stock'else 1)
  u=Image.fromarray(im).convert('RGB');u.thumbnail((340,290));M.paste(u,(j*340,i*310+20));d.text((j*340+3,i*310+3),f'{a}/{yaw} {name}',fill='black')
  change=int(np.any(im!=neighbor,axis=2).sum());row={'angle':a,'yaw':yaw,'mode':name,'changedFromNeighbor':change}
  if yaw==315:
   x=im[roi[1]:roi[3],roi[0]:roi[2]];bb=beige(x);prev=beige(neighbor[roi[1]:roi[3],roi[0]:roi[2]]);bb0=beige(stock[roi[1]:roi[3],roi[0]:roi[2]])
   row.update(beigeProxy=int(bb.sum()),newVsStock=int((bb&~bb0).sum()),removedVsStock=int((bb0&~bb).sum()),newVsNeighbor=int((bb&~prev).sum()),removedVsNeighbor=int((prev&~bb).sum()))
   C.paste(Image.fromarray(x).convert('RGB').resize((340,256)),(j*340,i*280+22));dc.text((j*340+3,i*280+3),f'{a} {name} beige={row["beigeProxy"]}',fill='black')
  rows.append(row)
M.save(D/'rayfit-montage1430.jpg',quality=93);C.save(D/'rayfit-crop1430.jpg',quality=95)
(D/'rayfit-actual-proof1430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'rawFramesVerified':18,'normalRows':2,'sameBodyRigCamera':True,'exactReturnAndGuard':True,'releaseReady':False},indent=2));print(rows)
