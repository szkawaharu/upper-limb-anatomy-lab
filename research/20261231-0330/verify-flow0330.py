"""Independent actual ordinary WebGL1 raw RGBA, matched camera/rig/body,
and rendered alternative contour witness. Static diagnostic only."""
from pathlib import Path
import json,gzip,hashlib,numpy as np
from PIL import Image,ImageDraw
D=Path('work0330');R=D/'actual-flow';O=D/'results';H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(R/'receipt.json'));old=json.load(gzip.open(D/'repo/research/20261231-0230/compare-receipt0230.json.gz'));broad=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));m=json.load(open(D/'payload/trap-compare-manifest.json'));fm=json.load(open(D/'flow-payload/flow-manifest0330.json'));assert r['complete']and not r['errors']and not r['releaseReady']and len(r['frames'])==20
images=[]
for i,f in enumerate(r['frames']):
 im=np.array(Image.open(R/f'trap-compare-{i}.png').convert('RGBA'));assert im.shape==(620,740,4)and H(im[::-1].tobytes())==f['capture']['sha']and f['capture']['err']==0 and len(f['visible'])==17;images.append(im)
 exp=f['mode']!='stock'and f['angle']in (30,60,90);assert bool(f['draws'])==exp;assert all(x['angle']==f['angle']and x['kind']=='v59TrapUpper'and x['faces']==m['faces']*3 for x in f['draws'])
for i,j in [(0,0),(1,1),(4,2),(7,4),(8,5),(11,6)]:
 assert r['frames'][i]['capture']['sha']==old['frames'][j]['capture']['sha'],(i,j)
stock90=next(x for x in broad['stockFrames']if x['angle']==90 and x['yaw']==315)
assert r['frames'][14]['capture']['sha']==stock90['capture']['sha']
for ii in [[0,1,2,3],[4,5,6],[7,8,9,10],[11,12,13],[14,15]]:
 for i in ii[1:]:
  for k in ('camera','fullPose','bones','visible'):assert r['frames'][i][k]==r['frames'][ii[0]][k]
for i,j in [(2,16),(3,17),(18,19)]:
 assert np.array_equal(images[i],images[j]);assert all(r['frames'][i][k]==r['frames'][j][k]for k in ('camera','fullPose','bones','visible'))
assert len(r['uploads'])==7
for u in r['uploads']:
 row=next(x for x in m['rows']if x['angle']==u['angle'])if u['mode']=='candidate'else next(x for x in fm['rows']if x['mode']==u['mode']and x['angle']==u['angle'])
 assert u['positionSHA']==row['positionSHA']and u['indexSHA']==m['facesSHA']and u['indexExact']and u['faces']==m['faces']
def beige(im):
 r,g,b=np.moveaxis(im[:,:,:3].astype(float),-1,0);return (r>=g)&(g>=b)&(g>70)&(g>r*.70)&(b>g*.60)
def foreground(im):
 bg=im[30,700,:3].astype(int);return np.any(np.abs(im[:,:,:3].astype(int)-bg)>4,axis=2)
targets=json.load(open(O/'shoulder-targets0330.json'))['rows'];rows=[]
for stock,hist,slab,dyn in [(0,1,2,3),(7,8,9,10)]:
 a=r['frames'][stock]['angle'];flap=np.s_[157:203,335:403];oldFlap=foreground(images[stock])&~foreground(images[hist]);p=[x['pixel']for x in targets if x['angle']==a and x['yaw']==315]
 for k in [stock,hist,slab,dyn]:
  f=foreground(images[k]);b=beige(images[k]);row={'angle':a,'mode':r['frames'][k]['mode'],'actualBeigeROI':int(b[155:235,320:450].sum()),'actualOldFlapForegroundPixels':int(oldFlap[flap].sum()),'oldFlapResidualPixels':int((oldFlap&f)[flap].sum()),'newForegroundVsHistoricalFlapROI':int((f&~foreground(images[hist]))[flap].sum()),'sourceSupportedPixelsStillBeige':sum(bool(b[y,x])for y,x in p),'sourceTargetCount':len(p),'changedPixelsVsHistorical':int(np.any(images[k]!=images[hist],axis=2).sum())};rows.append(row)
# side comparison to previously validated stock captures; no CPU bone attribution in side.
side=[]
for j,oldidx in [(4,3),(11,7)]:
 for k in (j,j+1,j+2):
  b=beige(images[k]);side.append({'angle':r['frames'][k]['angle'],'mode':r['frames'][k]['mode'],'beigeROI':int(b[155:235,320:450].sum()),'changedPixelsVsStock':int(np.any(images[k]!=images[j],axis=2).sum())})
out={'scope':__doc__,'rows':rows,'sideRows':side,'rawFrames':len(images),'priorStockHistoricalExact':True,'returnFallbackExact':True,'uploads':r['uploads'],'releaseReady':False}
(O/'flow-actual0330-proof.json').write_text(json.dumps(out,indent=2));(O/'flow-actual0330-receipt.json.gz').write_bytes(gzip.compress((R/'receipt.json').read_bytes(),mtime=0));print(rows)
# Actual compact matched image montage, no retouching.
im=Image.new('RGB',(1000,660),'white');dr=ImageDraw.Draw(im)
for i,inds in enumerate([(0,1,2,3),(7,8,9,10),(14,15)]):
 for n,k in enumerate(inds):
  p=Image.fromarray(images[k]).convert('RGB').crop((260,90,500,300)).resize((232,194));x=n*250;y=i*220;im.paste(p,(x,y+20));dr.text((x+3,y+2),f"{r['frames'][k]['angle']} deg | {r['frames'][k]['mode']}",fill='black')
im.save(O/'flow-actual0330-crop.jpg',quality=90)
