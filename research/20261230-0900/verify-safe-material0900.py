import json,hashlib, numpy as np
from PIL import Image, ImageDraw
from pathlib import Path
D=Path('work0900/safe-material-actual'); r=json.loads((D/'receipt.json').read_text())
W=np.load('work0800/results/visual-layer-witness0800.npz')
H=lambda b:hashlib.sha256(b).hexdigest()
def get(p,x):
 a=np.array(Image.open(D/p).convert('RGBA')); assert H(a[::-1].tobytes())==x['capture']['sha'];return a[:,:,:3].astype(np.int16)
def beige(a):
 R,G,B=a.transpose(2,0,1);return (R>115)&(G>100)&(B>75)&(R>G)&(G>B)&(R-G<60)&(G-B<60)&(R/np.maximum(B,1)<1.8)
assert r['complete'] and not r['errors'] and not r['releaseReady']; assert len(r['uploads'])==6
for u in r['uploads']: assert u['actualPosition']==u['vSHA'] and u['indexExact']
rows=[];ims=[]
for i,f in enumerate(r['frames']):
 p=f"{f['view']}-{f['mode']}-{i}.png";a=get(p,f['r']);ims.append(a);assert len(f['r']['visible'])>=17
for i in range(0,len(ims),4):
 v=r['frames'][i]['view'];stock,candidate,base,ret=ims[i:i+4];assert np.array_equal(candidate,ret)
 old=beige(base);new=beige(candidate);pix=W[v+'-pixel'];w=np.zeros(old.shape,bool);w[tuple(pix.T)]=True
 rows.append({'view':v,'coarseRecovered':int((old&~new).sum()),'coarseNew':int((new&~old).sum()),'confirmedRecovered':int((old&~new&w).sum()),'confirmedTotal':len(pix),'changed':int(np.any(base!=candidate,2).sum()),'changedGT8':int((np.max(abs(base-candidate),2)>8).sum()), 'renderMs':[r['frames'][j]['r']['capture']['finish'] for j in range(i,i+4)]})
for g in r['guards']:
 a=get(f"stock-{g['angle']:g}-{g['plane']:g}.png",g['a']);b=get(f"guard-{g['angle']:g}-{g['plane']:g}.png",g['b']);assert np.array_equal(a,b)
print(json.dumps(rows,indent=2))
# montage
out=Image.new('RGB',(740*3,620*3))
for i in range(3):
 for j,k in enumerate([0,2,1]):out.paste(Image.fromarray(ims[4*i+k].astype('uint8')),(740*j,620*i))
out.resize((1110,930)).save('work0900/results/safe-material-actual-montage0900.jpg',quality=92)
(Path('work0900/results')/'safe-material-actual-proof0900.json').write_text(json.dumps({'scope':r['scope'],'artifactSHA':H(Path('work0900/safe-material-actual.zip').read_bytes()),'candidateSHA':r['manifest']['candidateSHA'],'baselineSHA':r['manifest']['baselineSHA'],'pngRGBAverified':16,'nativeUploadsVerified':6,'guards':2,'exactReturns':3,'rows':rows,'releaseReady':False},indent=2))
