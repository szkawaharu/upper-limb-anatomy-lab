"""Independently compare actual WebKit RGBA and exact source uploads.
All variants are failed research displays; same-body at one static angle
does not demonstrate device performance, clinical geometry or continuity."""
import json,hashlib,numpy as np
from PIL import Image,ImageDraw
from pathlib import Path
D=Path('work1030/coupled-actual');O=Path('work1030/results');H=lambda b:hashlib.sha256(b).hexdigest();r=json.loads((D/'receipt.json').read_text())
assert r['complete']and not r['errors']and not r['releaseReady'];modes=r['manifest']['modes'];assert len(r['uploads'])==len(modes)*3 and len(r['frames'])==3*(len(modes)+1)
for u in r['uploads']:assert u['actualPosition']==u['vSHA']and u['indexExact']
def get(name,x):
 a=np.array(Image.open(D/name).convert('RGBA'));assert H(a[::-1].tobytes())==x['capture']['sha'];return a[:,:,:3].astype(np.int16)
def beige(a):
 R,G,B=a.transpose(2,0,1);return (R>115)&(G>100)&(B>75)&(R>G)&(G>B)&(R-G<60)&(G-B<60)&(R/np.maximum(B,1)<1.8)
frames={};rows=[];images={}
for i,f in enumerate(r['frames']):
 name=f"87-{f['view']}-{f['mode']}-{i}.png";a=get(name,f['r']);assert len(f['r']['visible'])==17 and f['r']['guard'];frames[(f['view'],f['mode'])]=(a,f['r']);images[(f['view'],f['mode'])]=Image.fromarray(a.astype(np.uint8))
W=np.load('work0800/results/visual-layer-witness0800.npz');maskMeta=json.load(open('work0900/results/material-visual-masks0900.json'));camByView={x['view']:x['camera'] for x in maskMeta['cameraRows']} if 'view' in maskMeta['cameraRows'][0] else dict(zip(['oblique315','lateral','oblique'],[x['camera']for x in maskMeta['cameraRows']]))
# camera matched with existing pixel witness explicitly
for view in ['lateral','oblique','oblique315']:
 base,ref=frames[(view,'fixed')];old=beige(base);stock,stockRef=frames[(view,'stock')];stockMask=beige(stock);cam=ref['camera'];expected=camByView[view];camMatch=cam==expected
 pix=W[view+'-pixel'];w=np.zeros(old.shape,bool);w[tuple(pix.T)]=True
 for mode in modes:
  a,f=frames[(view,mode)];assert f['camera']==ref['camera']and f['bones']==ref['bones']and f['fullPose']==ref['fullPose'];now=beige(a);row={'view':view,'model':mode,'coarseNew':int((now&~old).sum()),'coarseRecovered':int((old&~now).sum()),'changedGT8':int((np.max(abs(base-a),2)>8).sum()),'renderMs':f['capture']['finish'],'priorWitnessCameraExact':camMatch}
  if camMatch:row.update({'confirmedSourceWitnessRecovered':int((old&~now&w).sum()),'confirmedSourceWitnessNew':int((now&~old&w).sum())})
  rows.append(row)
for f in r['returns']:
 a=get(f"return-lateral-{f['mode']}.png",f['r']);assert np.array_equal(a,frames[('lateral',f['mode'])][0])
for g in r['guards']:
 a=get(f"guard-{g['angle']:g}-{g['plane']:g}.png",g['a']);b=get(f"stock-{g['angle']:g}-{g['plane']:g}.png",g['b']);assert np.array_equal(a,b)
# Compact matched views with explicit model labels; display actual raw
# pixels only, no synthetic overlays or anatomical claims.
views=['lateral','oblique','oblique315'];allm=['stock']+modes;cellW=370;cellH=330
out=Image.new('RGB',(cellW*len(allm),cellH*len(views)),(26,28,30));draw=ImageDraw.Draw(out)
for y,view in enumerate(views):
 for x,mode in enumerate(allm):
  im=images[(view,mode)];im.thumbnail((cellW,cellH-27));out.paste(im,(x*cellW+(cellW-im.width)//2,y*cellH+27));draw.text((x*cellW+8,y*cellH+8),f'{view} | {mode}',fill='white')
out.save(O/'coupled-actual-montage1030.jpg',quality=92)
res={'scope':__doc__,'artifact':18201507711,'zipSHA':H(Path('work1030/coupled-actual.zip').read_bytes()),'nativeUploadsVerified':len(r['uploads']),'pngRGBAverified':len(r['frames'])+len(r['returns'])+2*len(r['guards']),'exactReturns':len(r['returns']),'guards':len(r['guards']),'rows':rows,'releaseReady':False};(O/'coupled-actual-proof1030.json').write_text(json.dumps(res,indent=2));(O/'coupled-actual-receipt1030.json').write_text(json.dumps(r,indent=2));print(json.dumps(res,indent=2))
