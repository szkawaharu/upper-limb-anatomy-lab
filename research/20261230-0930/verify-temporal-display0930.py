"""Verify actual original WebKit same-body temporal triple capture.
No clinical, real-device or between-sample acceptance."""
import json,hashlib,numpy as np
from PIL import Image
from pathlib import Path
D=Path('work0930/temporal-actual');O=Path('work0930/results');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.loads((D/'receipt.json').read_text());assert r['complete']and not r['errors']and not r['releaseReady'];assert len(r['uploads'])==18 and len(r['frames'])==18 and len(r['returns'])==3 and len(r['guards'])==2
for u in r['uploads']:assert u['actualPosition']==u['vSHA'] and u['indexExact']
def get(name,x):
 a=np.array(Image.open(D/name).convert('RGBA'));assert H(a[::-1].tobytes())==x['capture']['sha'];return a[:,:,:3].astype(np.int16)
def beige(a):
 R,G,B=a.transpose(2,0,1);return (R>115)&(G>100)&(B>75)&(R>G)&(G>B)&(R-G<60)&(G-B<60)&(R/np.maximum(B,1)<1.8)
frames={};rows=[];ims=[]
for i,f in enumerate(r['frames']):
 name=f"{f['angle']:g}-{f['view']}-{f['mode']}-{i}.png";a=get(name,f['r']);ims.append(a);assert len(f['r']['visible'])==17;frames[(f['angle'],f['view'],f['mode'])]=a
W=np.load('work0800/results/visual-layer-witness0800.npz')
for i in range(0,len(ims),3):
 f=r['frames'][i];ang=f['angle'];view=f['view'];stock,base,candidate=ims[i:i+3];old,new=beige(base),beige(candidate);row={'angle':ang,'view':view,'coarseNew':int((new&~old).sum()),'coarseRecovered':int((old&~new).sum()),'changed':int(np.any(base!=candidate,2).sum()),'changedGT8':int((np.max(abs(base-candidate),2)>8).sum()),'renderMs':[r['frames'][j]['r']['capture']['finish']for j in range(i,i+3)]}
 if ang==87:
  pix=W[view+'-pixel'];w=np.zeros(old.shape,bool);w[tuple(pix.T)]=True;row['confirmedRecovered87Only']=int((old&~new&w).sum());row['confirmedNew87Only']=int((new&~old&w).sum())
  prev=Path('work0930/pixel-actual');prevR=json.loads((prev/'receipt.json').read_text())if (prev/'receipt.json').exists()else None
  if prevR:
   k=next(j for j,x in enumerate(prevR['frames'])if x['view']==view and x['mode']=='candidate');row['matchesPrior87ActualRGBA']=r['frames'][i+2]['r']['capture']['sha']==prevR['frames'][k]['r']['capture']['sha']
 rows.append(row)
for f in r['returns']:
 a=get(f"return-{f['angle']:g}-{f['view']}.png",f['r']);assert np.array_equal(a,frames[(f['angle'],f['view'],'candidate')])
for g in r['guards']:
 a=get(f"guard-{g['angle']:g}-{g['plane']:g}.png",g['a']);b=get(f"stock-{g['angle']:g}-{g['plane']:g}.png",g['b']);assert np.array_equal(a,b)
out=Image.new('RGB',(740*6,620*3))
for i in range(3):
 for j in range(6):out.paste(Image.fromarray(ims[6*i+j].astype('uint8')),(740*j,620*i))
out.resize((2220,930)).save(O/'temporal-actual-montage0930.jpg',quality=92)
obj={'scope':__doc__,'artifactSHA':H(Path('work0930/temporal-actual.zip').read_bytes()),'coeffSHA':r['manifest']['coeffSHA'],'pngRGBAverified':25,'nativeUploadsVerified':18,'guards':2,'exactReturns':3,'rows':rows,'releaseReady':False};(O/'temporal-actual-proof0930.json').write_text(json.dumps(obj,indent=2));print(json.dumps(obj,indent=2))
