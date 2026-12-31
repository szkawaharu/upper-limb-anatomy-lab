"""Independent measured 30-degree same-body stock / upper-only / four
common-chart actual render comparison. Color/silhouette proxy only."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-middle1430.json'));assert r['complete']and not r['errors']and len(r['frames'])==15 and len(n['rows'])==3
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and a.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle']==60:assert x['bones']==m['rig']['60']and x['guard']
 else:assert not x['guard']and not x['draws']
 frames.append(a)
assert np.array_equal(frames[3],frames[12])and np.array_equal(frames[13],frames[14])
M=Image.new('RGB',(4*330,3*310),'white');d=ImageDraw.Draw(M);C=Image.new('RGB',(4*360,282),'white');dc=ImageDraw.Draw(C);rows=[]
def beige(img):
 R,G,B=np.moveaxis(img[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
roi=(315,135,495,265)
for i,yaw in enumerate([315,270,225]):
 stock=frames[i*4];upper=frames[i*4+1];base=r['frames'][i*4]
 for j,name in enumerate(['stock','upper','midguide','midguard']):
  q=r['frames'][i*4+j];im=frames[i*4+j];assert (q['angle'],q['yaw'],q['mode'])==(60,yaw,name)
  for k in ['camera','bones','fullPose','visible']:assert q[k]==base[k]
  assert len(q['draws'])==[0,1,2,2][j]
  u=Image.fromarray(im).convert('RGB');u.thumbnail((330,290));M.paste(u,(j*330,i*310+20));d.text((j*330+4,i*310+4),f'60/{yaw} {name}',fill='black')
  row={'angle':60,'yaw':yaw,'mode':name,'changedFromUpperOnly':int(np.any(im!=upper,axis=2).sum())}
  if yaw==315:
   x=im[roi[1]:roi[3],roi[0]:roi[2]];bb=beige(x);prev=beige(upper[roi[1]:roi[3],roi[0]:roi[2]]);bb0=beige(stock[roi[1]:roi[3],roi[0]:roi[2]])
   row.update(beigeProxy=int(bb.sum()),newVsStock=int((bb&~bb0).sum()),removedVsStock=int((bb0&~bb).sum()),newVsUpper=int((bb&~prev).sum()),removedVsUpper=int((prev&~bb).sum()))
   C.paste(Image.fromarray(x).convert('RGB').resize((360,260)),(j*360,22));dc.text((j*360+3,3),f'{name} beige={row["beigeProxy"]}',fill='black')
  rows.append(row)
M.save(D/'middle-montage1430.jpg',quality=93);C.save(D/'middle-crop1430.jpg',quality=95)
(D/'middle-actual-proof1430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'rawFramesVerified':15,'normalRows':3,'sameBodyRigCamera':True,'exactReturnAndGuard':True,'releaseReady':False},indent=2));print(rows)
