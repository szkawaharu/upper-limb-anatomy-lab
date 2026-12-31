"""Actual same-body 135° and 171° measured visual comparison of stock, old cut,
ambient material chart and boneguard. Independent 15 raw RGBA hashes,
actual source/rig/camera/return/guard with normal proof. Silhouette /
color proxy only, not exact anatomical bone segmentation or device."""
from pathlib import Path
import numpy as np,json,hashlib,sys,gzip
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-proof1400.json'));assert r['complete']and not r['errors']and len(r['frames'])==23 and len(n['rows'])==4
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and a.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle'] in [135,171]:assert x['bones']==m['rig'][str(x['angle'])]and x['guard']
 else:assert not x['guard']and not x['draws']
 frames.append(a)
assert r['frames'][4]['capture']['sha']==r['frames'][20]['capture']['sha'] and r['frames'][21]['capture']['sha']==r['frames'][22]['capture']['sha'];assert np.array_equal(frames[4],frames[20])and np.array_equal(frames[21],frames[22])
M=Image.new('RGB',(5*370,4*330),'white');dr=ImageDraw.Draw(M);rows=[]
for iy,(angle,yaw) in enumerate([(135,315),(135,270),(135,225),(171,315)]):
 ix=iy*5;stock=frames[ix];old=frames[ix+1];base=r['frames'][ix]
 for j,(name,img)in enumerate(zip(['stock','old-cut','ambient','boneguard','neighbor'],frames[ix:ix+5])):
  q=r['frames'][ix+j];assert (q['yaw'],q['angle'],q['mode'])==(yaw,angle,name)
  for k in ['camera','bones','fullPose','visible']:assert q[k]==base[k]
  u=Image.fromarray(img).convert('RGB');u.thumbnail((370,310));M.paste(u,(j*370,iy*330+20));dr.text((j*370+4,iy*330+4),f'{angle}/{yaw} {name}',fill='black')
  if name=='stock':continue
  # Foreground from background source pixel dominant top-left patch;
  # exact RGBA changes and conservative silhouette threshold only.
  bg=stock[0,0,:3].astype(int);mask=lambda x:np.max(np.abs(x[:,:,:3].astype(int)-bg),axis=2)>12
  a=mask(old);b=mask(img);ss=mask(stock);d=np.abs(img[:,:,:3].astype(int)-old[:,:,:3].astype(int))
  rows.append({'angle':angle,'yaw':yaw,'mode':name,'pixelsChangedFromOldCut':int(np.any(img!=old,axis=2).sum()),'meanAbsRGBFromOldCut':float(d.mean()),'foregroundAddedVsOldCut':int((b&~a).sum()),'foregroundRemovedVsOldCut':int((a&~b).sum()),'foregroundAddedVsStock':int((b&~ss).sum()),'foregroundRemovedVsStock':int((ss&~b).sum()),'backgroundColor':bg.tolist()})
M.save(D/'trap-ambient-montage1400.jpg',quality=93)
(D/'trap-ambient-actual-proof1400.json').write_text(json.dumps({'scope':__doc__,'rawFramesVerified':23,'normalRows':4,'sameBodyRigCamera':True,'exactRepeatAndStockGuard':True,'rows':rows,'releaseReady':False},indent=2));print(rows)
