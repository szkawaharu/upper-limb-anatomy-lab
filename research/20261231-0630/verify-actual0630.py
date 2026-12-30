"""Independent raw RGBA, same body, original pose/contact source and exact
upload verification. Actual WebKit static render, not physical device."""
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np,json,gzip,hashlib,sys
D=Path('work0630');O=D/'results';kind=sys.argv[1];R=D/f'actual-{kind}';P=D/('render-payload'if kind=='stage'else'joint-render-payload');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(R/'receipt.json'));m=json.load(open(P/f'{kind}-manifest0630.json'));prior=json.load(gzip.open('work0330/repo/research/20261231-0600/actual-delt0600-receipt.json.gz'))
n=17 if kind=='stage'else 15;assert r['complete']and not r['errors']and not r['releaseReady']and len(r['frames'])==n;imgs=[]
groups=[(0,4),(4,8),(8,12)]if kind=='stage'else [(0,2),(2,4),(4,6),(6,8),(8,10)]
for i,f in enumerate(r['frames']):
 im=np.array(Image.open(R/f'trap-compare-{i}.png').convert('RGBA'));assert im.shape==(620,740,4)and H(im[::-1].tobytes())==f['capture']['sha']and f['capture']['err']==0 and len(f['visible'])==17;imgs.append(im)
 for a,b in groups:
  if a<=i<b:
   for k in ('camera','fullPose','bones','visible'):assert f[k]==r['frames'][a][k],(i,k)
 for x in f['draws']:
  q=next(z for z in m['rows'] if z['kind']==x['kind']and z['angle']==x['angle']and f['mode']in z['modes']);assert x['faces']==3*q['faces']
assert len(r['uploads'])==len(m['rows'])==(17 if kind=='stage'else 15)
for u in r['uploads']:
 q=next(x for x in m['rows']if x['kind']==u['kind']and x['angle']==u['angle']and x['modes']==u['modes']);assert q['positionSHA']==u['positionSHA']and q['facesSHA']==u['indexSHA']and q['vertices']==u['vertices']and q['faces']==u['faces']and u['indexExact']
mapping=((0,0),(4,3),(8,6),(13,9),(16,16))if kind=='stage'else ((2,0),(4,3),(6,6),(8,12),(11,9),(14,16))
for i,j in mapping:assert r['frames'][i]['capture']['sha']==prior['frames'][j]['capture']['sha'],(i,j)
repeats=((1,12),(13,14),(15,16))if kind=='stage'else((3,10),(11,12),(13,14))
for i,j in repeats:
 assert np.array_equal(imgs[i],imgs[j]);assert all(r['frames'][i][k]==r['frames'][j][k]for k in ('camera','fullPose','bones','visible'))
def fg(im):
 bg=im[30,700,:3].astype(int);return np.any(np.abs(im[:,:,:3].astype(int)-bg)>4,axis=2)
def beige(im):
 R,G,B=np.moveaxis(im[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[]
for a,b in groups:
 for i in range(a+1,b):
  f=r['frames'][i];x=imgs[a];y=imgs[i];mask=fg(x);my=fg(y);be=beige(x);by=beige(y);roi=np.s_[100:300,290:520];xs=np.arange(290,520);X=np.broadcast_to(xs,(225,len(xs)));p=np.where(mask[75:300,290:520],X,-1).max(1);q=np.where(my[75:300,290:520],X,-1).max(1);sel=(p>=0)&(q>=0);d=p[sel]-q[sel]
  row={'angle':f['angle'],'yaw':f['yaw'],'mode':f['mode'],'baselineMode':r['frames'][a]['mode'],'changedPixels':int(np.any(x!=y,2).sum()),'foregroundDifference':int((mask!=my).sum()),'foregroundAdded':int((my&~mask).sum()),'foregroundRemoved':int((mask&~my).sum()),'beigeROI':int(by[roi].sum()),'baselineBeigeROI':int(be[roi].sum()),'beigeROIAdded':int((by&~be)[roi].sum()),'beigeROIRemoved':int((be&~by)[roi].sum()),'rightShrinkMaxPx':int(d.max(initial=0)),'rightGrowMaxPx':int(-d.min(initial=0)),'rightRowsShrinkOver2':int((d>2).sum()),'rightRowsGrowOver2':int((d<-2).sum()),'jsMs':f['capture']['js'],'finishMs':f['capture']['finish']};rows.append(row);print(row,flush=True)
out={'scope':__doc__,'rawFrames':len(imgs),'priorHashesExact':True,'repeatFallbackExact':True,'uploads':r['uploads'],'rows':rows,'releaseReady':False}
(O/f'actual-{kind}0630-proof.json').write_text(json.dumps(out,indent=2));(O/f'actual-{kind}0630-receipt.json.gz').write_bytes(gzip.compress((R/'receipt.json').read_bytes(),mtime=0))
cols=4 if kind=='stage'else 3;mont=Image.new('RGB',(cols*320,len(groups)*220),'white');dr=ImageDraw.Draw(mont)
for j,(a,b) in enumerate(groups):
 for u,i in enumerate(range(a,b)):
  f=r['frames'][i];im=Image.fromarray(imgs[i]).convert('RGB').crop((170,40,610,390));im.thumbnail((310,192));x=u*320;y=j*220;mont.paste(im,(x+(310-im.width)//2,y+22));dr.text((x+8,y+4),f"{f['angle']} deg yaw {f['yaw']} | {f['mode']}",fill='black')
 if b-a==2:
  diff=np.any(imgs[a]!=imgs[a+1],axis=2);im=Image.fromarray(np.where(diff[:,:,None],np.array([255,70,20]),imgs[a][:,:,:3]//3).astype(np.uint8)).crop((170,40,610,390));im.thumbnail((310,192));mont.paste(im,(640+(310-im.width)//2,j*220+22));dr.text((648,j*220+4),'changed pixels',fill='black')
mont.save(O/f'actual-{kind}0630-crop.jpg',quality=90)
