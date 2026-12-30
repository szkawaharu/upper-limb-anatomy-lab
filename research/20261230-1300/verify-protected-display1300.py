"""Independent actual WebKit neutral render proof. Bone-colour counts
are coarse display diagnostics, not anatomy or source-confirmed exposure.
All models remain unqualified and original public code is unchanged."""
from pathlib import Path
import numpy as np,json,hashlib
from PIL import Image,ImageDraw
D=Path('work1300/protected-actual');O=Path('work1300/results');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(D/'receipt.json'));assert r['complete']and not r['errors']and not r['releaseReady'];modes=r['manifest']['modes'];assert len(r['uploads'])==len(modes) and len(r['frames'])==3*(len(modes)+1)
for u in r['uploads']:assert u['actualPosition']==u['vSHA']and u['actualIndex']==u['fSHA']and u['indexExact']
def get(name,x):
 a=np.array(Image.open(D/name).convert('RGBA'));assert H(a[::-1].tobytes())==x['capture']['sha'];return a[:,:,:3].astype(np.int16)
def beige(a):
 R,G,B=a.transpose(2,0,1);return (R>115)&(G>100)&(B>75)&(R>G)&(G>B)&(R-G<60)&(G-B<60)&(R/np.maximum(B,1)<1.8)
frames={};imgs={};rows=[]
for i,f in enumerate(r['frames']):
 name=f"0-{f['view']}-{f['mode']}-{i}.png";a=get(name,f['r']);assert len(f['r']['visible'])==17 and f['r']['guard'];frames[(f['view'],f['mode'])]=(a,f['r']);imgs[(f['view'],f['mode'])]=Image.fromarray(a.astype(np.uint8))
for view in ['lateral','oblique','oblique315']:
 stock,ref=frames[(view,'stock')];base,bref=frames[(view,'protected-fixed')];old=beige(stock);fixed=beige(base)
 for mode in modes:
  a,f=frames[(view,mode)];assert f['camera']==ref['camera']and f['bones']==ref['bones']and f['fullPose']==ref['fullPose'];now=beige(a);row={'view':view,'mode':mode,'boneColourRecoveredVsStock':int((old&~now).sum()),'boneColourNewVsStock':int((now&~old).sum()),'boneColourRecoveredVsCommonFixed':int((fixed&~now).sum()),'boneColourNewVsCommonFixed':int((now&~fixed).sum()),'changedGT8VsStock':int((np.max(abs(stock-a),2)>8).sum()),'renderMs':f['capture']['finish']};rows.append(row)
 a,x=frames[(view,'protected-fixed')];b,y=frames[(view,'protected-slide')];rows.append({'view':view,'fixedVsSlideRawPixelsExact':x['capture']['sha']==y['capture']['sha'],'changedGT8':int((np.max(abs(a-b),2)>8).sum()),'anyChanged':int(np.any(a!=b,2).sum())})
 for mode in ['fixed','slide']:
  a,fa=frames[(view,'protected-'+mode)];b,fb=frames[(view,'rounded-'+mode)];aa=beige(a);bb=beige(b);rows.append({'view':view,'pairedMode':mode,'roundedVsProtectedChangedGT8':int((np.max(abs(a-b),2)>8).sum()),'roundedVsProtectedAnyChanged':int(np.any(a!=b,2).sum()),'roundedNewBeige':int((bb&~aa).sum()),'roundedRecoveredBeige':int((aa&~bb).sum()),'protectedRenderMs':fa['capture']['finish'],'roundedRenderMs':fb['capture']['finish']})
for f in r['returns']:
 a=get(f"return-lateral-{f['mode']}.png",f['r']);assert np.array_equal(a,frames[('lateral',f['mode'])][0])
for g in r['guards']:
 a=get(f"guard-{g['angle']:g}-{g['plane']:g}.png",g['a']);b=get(f"stock-{g['angle']:g}-{g['plane']:g}.png",g['b']);assert np.array_equal(a,b)
views=['lateral','oblique','oblique315'];names=['stock']+modes;cw=370;ch=330;out=Image.new('RGB',(cw*len(names),ch*3),(26,28,30));draw=ImageDraw.Draw(out)
for y,view in enumerate(views):
 for x,mode in enumerate(names):
  im=imgs[(view,mode)];im.thumbnail((cw,ch-27));out.paste(im,(x*cw+(cw-im.width)//2,y*ch+27));draw.text((x*cw+8,y*ch+8),f'{view} | {mode}',fill='white')
out.save(O/'protected-actual-montage1200.jpg',quality=92)
res={'scope':__doc__,'artifact':18209042882,'zipSHA':H(Path('work1300/protected-actual.zip').read_bytes()),'pngRGBAverified':len(r['frames'])+len(r['returns'])+2*len(r['guards']),'nativeUploadsVerified':len(r['uploads']),'returns':len(r['returns']),'guards':len(r['guards']),'rows':rows,'releaseReady':False}
(O/'protected-actual-proof1200.json').write_text(json.dumps(res,indent=2));(O/'protected-actual-receipt1200.json').write_text(json.dumps(r,indent=2));print(json.dumps(res,indent=2))

