"""Independent actual WebGL1 upper-trapezius-only bridge verification.
Other 16 muscles use original moving stock path; no lower native lat claim."""
import numpy as np,json,hashlib
from PIL import Image,ImageDraw
from pathlib import Path as P
D=P('work0700/actual');O=P('work0700/results');R=P('work0700/repo/research');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(D/'receipt.json'));p=json.load(open('/tmp/lower-guard0630/corrected-manifest.json'));assert p==r['corrected']and r['complete']and not r['errors']and not r['releaseReady']
base=json.load(open('/tmp/dual-trap0500/trap-manifest.json'));face=base['faceSHA']
def pic(f,c):
 a=np.asarray(Image.open(D/f).convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and not c['software']and not c['webgl2']and c['err']==0;return a
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];imgs={}
for fp,src in zip(r['frames'],r['poses']):
 e=fp['angle'];a,b=fp['base'],fp['corrected'];v=next(x for x in p['rows']if x['angle']==e);x=pic(f'base-{e:.8g}.png',a['capture']);y=pic(f'corrected-{e:.8g}.png',b['capture']);assert a['fullPose']==b['fullPose']==src['fullPose']and a['bones']==b['bones']==src['bones']and a['camera']==b['camera']and a['visible']==b['visible']==src['visible']and len(a['visible'])==17 and not a['runtimeReady']and not b['runtimeReady']and not a['gpu']if 'gpu'in a else True
 assert a['trapUpload']['position']==v['baseSHA']==H((P('/tmp/dual-trap0500')/f'trap-{e:.8g}.f32').read_bytes())and b['trapUpload']['position']==v['sha']==H((P('/tmp/lower-guard0630')/v['file']).read_bytes())and a['trapUpload']['index']==b['trapUpload']['index']==face and a['trapUpload']['indexExact']and b['trapUpload']['indexExact'] and a['trapCalls']['alloc']==b['trapCalls']['alloc']==3
 assert not a['runtimeReady']and not b['runtimeReady']and not a['draws']and not b['draws'];assert a['fullPose']==b['fullPose']==src['fullPose']and a['bones']==b['bones']==src['bones']and a['camera']==b['camera']and a['visible']==b['visible']==src['visible']and len(a['visible'])==17
 imgs[e]=(x,y);rows.append({'angle':e,'baseSHA':a['capture']['sha'],'correctedSHA':b['capture']['sha'],'changedPixels':int(np.any(x!=y,axis=2).sum()),'beigeROI':[int(beige(v)[155:235,320:450].sum())for v in [x,y]],'finishMs':b['capture']['finish'],'trapUpload':b['trapUpload']})
guards=[];returns=[]
for g in r['guards']:
 e,pl=g['angle'],g['plane'];a,b=g['a'],g['b'];assert np.array_equal(pic(f'guard-{e:.8g}-{pl:g}.png',a['capture']),pic(f'stock-{e:.8g}-{pl:g}.png',b['capture']))and not a['trapMatch']and not a['runtimeReady']and not a['trapDraw'];guards.append({'angle':e,'plane':pl,'sha':a['capture']['sha']})
for g in r['returns']:
 e=g['angle'];b=g['b'];a=next(x['corrected']for x in r['frames']if x['angle']==e);assert np.array_equal(pic(f'return-{e:g}.png',b['capture']),pic(f'corrected-{e:g}.png',a['capture']))and b['trapUpload']==a['trapUpload'];returns.append({'angle':e,'sha':b['capture']['sha']})
out={'scope':__doc__,'ci':52621628947,'artifact':18186284014,'zipSHA':H(P('work0700/lower-join.zip').read_bytes()),'lowerSHA':p['lowerCandidateSHA'],'higherSHA':p['highCandidateSHA'],'rows':rows,'guards':guards,'returns':returns,'rgbaCount':24,'releaseReady':False};(O/'lower-actual-proof0700.json').write_text(json.dumps(out,indent=2));cv=Image.new('RGB',(4*400,2*385),'white');dr=ImageDraw.Draw(cv)
for j,e in enumerate([85,86.5,87,90]):
 for k,v in enumerate(imgs[e]):
  im=Image.fromarray(v).convert('RGB');im.thumbnail((400,360));cv.paste(im,(j*400,k*385+23));dr.text((j*400+7,k*385+3),f'{e:g} deg '+('original'if k==0 else 'corrected'),fill='black')
cv.save(O/'lower-actual-montage0700.jpg',quality=90);print([(r['angle'],r['beigeROI'],r['changedPixels'])for r in rows])
