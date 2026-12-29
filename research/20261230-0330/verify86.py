import hashlib,json,pathlib
import numpy as np
from PIL import Image
p=pathlib.Path('recover0330/lat86')
h=lambda b:hashlib.sha256(b).hexdigest()
r=json.loads((p/'receipt.json').read_text());assert r['complete'] and not r['errors'] and not r['releaseReady']
views=['oblique315','right-lateral','right-oblique'];labels=['stock','native','return','stock-lat','native-lat','identify']
assert len(r['frames'])==18
a={};out={'artifact':18172905769,'artifactSHA':'9a6d000acd3500e581ed47c4027b89892436d5b44b4883b2743e0152f45e03ef','receiptSHA':h((p/'receipt.json').read_bytes()),'runtime':r['runtime'],'frames':[],'comparisons':[],'releaseReady':False}
for v in views:
 frames={f['label']:f['r'] for f in r['frames'] if f['view']==v};assert set(frames)==set(labels)
 first=frames['stock']
 for l,f in frames.items():
  raw=(p/(v+'-'+l+'.png')).read_bytes();x=np.array(Image.open(p/(v+'-'+l+'.png')).convert('RGBA'))
  assert h(x[::-1].tobytes())==f['capture']['sha'];assert f['capture']['err']==0 and not f['capture']['webgl2'] and not f['capture']['software']
  assert f['fullPose']==first['fullPose'] and f['bones']==first['bones'] and f['camera']==first['camera'] and len(f['visible'])==17 and f['match']
  assert bool(f['draws'])==(l in ['native','native-lat','identify'])
  if f['draws']: assert all(d['kind']=='lat' and d['angle']==86 and d['count']==683934 for d in f['draws'])
  a[v,l]=x
  out['frames'].append({'view':v,'label':l,'shaRGBA_bottom_up':f['capture']['sha'],'shaPNG':h(raw),'completeMs':f['capture']['finish'],'jsMs':f['capture']['js']})
 stock=a[v,'stock'];native=a[v,'native'];assert np.array_equal(stock,a[v,'return'])
 # Diagnostic coarse color mask, not segmentation or clinical assessment.
 def blue(x):
  z=x[:,:,:3].astype(float);rr,gg,bb=np.moveaxis(z,-1,0)
  return (bb>rr*1.3)&(gg>rr*1.25)&(bb>gg*1.05)&(rr>20)
 masks=[blue(a[v,l]) & ~blue(a[v,base]) for l,base in [('stock-lat','stock'),('native-lat','native')]]
 out['comparisons'].append({'view':v,'changedOrdinaryPixels':int(np.any(stock!=native,axis=-1).sum()),'returnExact':True,'approxTintMaskStock':int(masks[0].sum()),'approxTintMaskNative':int(masks[1].sum()),'approxTintAdded':int((masks[1]&~masks[0]).sum()),'approxTintRemoved':int((masks[0]&~masks[1]).sum())})
out['observations']='Actual ordinary WebGL1 three static views. Native lat changes visible lower lateral/back contour; shoulder ridge/white exposures under deltoid and other stock shapes remain, especially rear and right oblique. Diagnostic pre-late-bone candidate; no release, physical test, contact or full-motion claim.'
pathlib.Path('recover0330/visual86-proof0330.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out['comparisons'],indent=2));print('all 18 image captures verified and 3 returns exact')
