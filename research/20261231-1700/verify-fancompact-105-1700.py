"""Independent measured 105-degree same-body stock / upper-only / four
common-chart actual render comparison. Color/silhouette proxy only."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-fancompact-105-1700.json'));assert r['complete']and not r['errors']and len(r['frames'])==11 and len(n['rows'])==4
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and a.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle']==105:assert x['guard'] and all(np.max(np.abs(np.array(x['bones'][b][k])-np.array(v)))<=1e-12 for b,o in m['rig']['105'].items() for k,v in o.items())
 else:assert not x['guard']and not x['draws']
 frames.append(a)
assert np.array_equal(frames[3],frames[8])and np.array_equal(frames[9],frames[10])
M=Image.new('RGB',(4*330,2*310),'white');d=ImageDraw.Draw(M);C=Image.new('RGB',(4*360,282),'white');dc=ImageDraw.Draw(C);rows=[]
def beige(img):
 R,G,B=np.moveaxis(img[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
roi=(315,135,495,265)
for i,yaw in enumerate([315,270]):
 stock=frames[i*4];upper=frames[i*4+1];base=r['frames'][i*4]
 for j,name in enumerate(['stock','full','fan','preserved']):
  q=r['frames'][i*4+j];im=frames[i*4+j];assert (q['angle'],q['yaw'],q['mode'])==(105,yaw,name)
  for k in ['camera','bones','fullPose','visible']:assert q[k]==base[k]
  assert len(q['draws'])==[0,2,2,2][j]
  u=Image.fromarray(im).convert('RGB');u.thumbnail((330,290));M.paste(u,(j*330,i*310+20));d.text((j*330+4,i*310+4),f'105/{yaw} {name}',fill='black')
  row={'angle':105,'yaw':yaw,'mode':name,'captureElapsedMs':q['captureElapsedMs'],'changedFromFull':int(np.any(im!=upper,axis=2).sum())}
  if yaw==315:
   x=im[roi[1]:roi[3],roi[0]:roi[2]];bb=beige(x);prev=beige(upper[roi[1]:roi[3],roi[0]:roi[2]]);bb0=beige(stock[roi[1]:roi[3],roi[0]:roi[2]])
   row.update(beigeProxy=int(bb.sum()),newVsStock=int((bb&~bb0).sum()),removedVsStock=int((bb0&~bb).sum()),newVsFull=int((bb&~prev).sum()),removedVsFull=int((prev&~bb).sum()))
   C.paste(Image.fromarray(x).convert('RGB').resize((360,260)),(j*360,22));dc.text((j*360+3,3),f'{name} beige={row["beigeProxy"]}',fill='black')
  rows.append(row)
M.save(D/'fancompact-105-montage1630.jpg',quality=93);C.save(D/'fancompact-105-crop1630.jpg',quality=95)
(D/'fancompact-105-actual-proof1630.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'rawFramesVerified':11,'normalRows':4,'sameBodyRigCamera':True,'exactReturnAndGuard':True,'releaseReady':False},indent=2));print(rows)
