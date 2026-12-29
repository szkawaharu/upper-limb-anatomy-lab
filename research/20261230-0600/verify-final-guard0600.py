"""Independent validation of all actual original WebGL1 raw image and exact
transfer receipts. Compare same angle/camera/bones with original and prior
relative candidate. Not an actual physical iPhone or publication test."""
from pathlib import Path as P
import json,hashlib,numpy as np
from PIL import Image,ImageDraw
H=lambda b:hashlib.sha256(b).hexdigest()
D=P('work0600/actual0600');R=P('work0530/repo/research');O=P('work0600/stage/research/20261230-0600');P0=P('work0530/stage/research/20261230-0530')
r=json.load(open(D/'receipt.json'));prior=json.load(open(P0/'dual-high-proof0530.json'));relative=json.load(open(P0/'corrected-dual-proof0530.json'));assert r['complete']and not r['errors']and not r['releaseReady']
lat={x['angle']:x['sha']for x in json.load(open(R/'20261230-0230/field-reference-hashes0200.json'))};m=json.load(open(R/'20261230-0500/p90-native-high-pack0500.json'));trap=dict(zip(m['ranges'][0]['anglesReverse'],m['ranges'][0]['frameSHA']))
z=np.load(O/'absolute-contact-guard-final0600.npz');p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');A=p['anglesDeg'];B=p['nodesWorldFloat32'];B[:,z['index']]=z['position'];rows=[];imgs={}
assert r['corrected']['candidateSHA']==H((O/'absolute-contact-guard-final0600.npz').read_bytes())
def verify(f,c):
 a=np.asarray(Image.open(D/f).convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and not c['software']and not c['webgl2']and c['err']==0;return a
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
for i,fp in enumerate(r['frames']):
 e=fp['angle'];a,b=fp['base'],fp['corrected'];assert a['fullPose']==b['fullPose']and a['bones']==b['bones']and a['camera']==b['camera']and len(a['visible'])==17 and a['visible']==b['visible']
 assert a['trapUpload']['position']==trap[e]and b['trapUpload']['position']==H(B[np.searchsorted(A,e)].tobytes())and a['trapUpload']['index']==b['trapUpload']['index']==m['faceSHA']and a['trapUpload']['indexExact']and b['trapUpload']['indexExact']
 assert a['gpu']==b['gpu']and a['gpu']['position']==lat[e]and a['trapCalls']['alloc']==b['trapCalls']['alloc']==3
 old=next((x for x in prior['rows']if x['angle']==e),None)
 if old:assert a['capture']['sha']==old['rgbaSHA']
 ai=verify(f'base-{e:.8g}.png',a['capture']);bi=verify(f'corrected-{e:.8g}.png',b['capture']);imgs[e]=(ai,bi)
 z0={'angle':e,'baseSHA':a['capture']['sha'],'correctedSHA':b['capture']['sha'],'changedPixels':int(np.any(ai!=bi,axis=-1).sum()),'beigeROI':[int(beige(v)[155:235,320:450].sum())for v in (ai,bi)],'trapUpload':b['trapUpload'],'latUpload':b['gpu'],'baseFinishMs':a['capture']['finish'],'correctedFinishMs':b['capture']['finish']}
 rel=next((x for x in relative['rows']if x['angle']==e),None)
 if rel:
  ri=np.asarray(Image.open(P('work0530/corrected0530')/f'corrected-{e:.8g}.png').convert('RGBA'));assert H(ri[::-1].tobytes())==rel['correctedSHA'];z0['relativeBeigeROI']=int(beige(ri)[155:235,320:450].sum());z0['relativeDifferencePixels']=int(np.any(ri!=bi,axis=-1).sum())
  if e==90:assert np.array_equal(ri,bi) and b['trapUpload']['position']==rel['trapUpload']['position']
 if e==90:
  q0=np.load(R/'20261230-0330/shoulder-provenance0330.npz');pix=q0['pixel'];ray=json.load(open(R/'20261230-0400/source-ray0400.json'))['rows'];src52=np.array([x['bone']=='clavicle'and x.get('neutralFirstCrossMm',1e5)<=20 for x in ray]);assert src52.sum()==52
  z0['source52Beige']=[int(beige(v)[155:235,320:450][pix[:,0],pix[:,1]][src52].sum())for v in (ai,bi)]
 rows.append(z0);source=r['poses'][i];assert source['bones']==a['bones']and source['fullPose']==a['fullPose']and source['visible']==a['visible']
guards=[]
for g in r['guards']:
 e,pl=g['angle'],g['plane'];a,b=g['a'],g['b'];assert a['capture']['sha']==b['capture']['sha']and not a['trapMatch']and not a['runtimeReady']and not a['trapDraw'];assert np.array_equal(verify(f'guard-{e:.8g}-{pl:g}.png',a['capture']),verify(f'stock-{e:.8g}-{pl:g}.png',b['capture']));guards.append({'angle':e,'plane':pl,'sha':a['capture']['sha']})
meta=json.load(open('work0600/actual-artifact0600.json'))
out={'scope':__doc__,'ci':52616410947,'artifact':meta['artifact'],'zipSHA':meta['zipSHA'],'candidateSHA':r['corrected']['candidateSHA'],'rows':rows,'guards':guards,'rgbaCount':22,'releaseReady':False}
(O/'final-guard-actual-proof0600.json').write_text(json.dumps(out,indent=2));cv=Image.new('RGB',(3*480,2*430),'white');dr=ImageDraw.Draw(cv)
for j,e in enumerate([87,88.5,90]):
 for k,v in enumerate(imgs[e]):
  im=Image.fromarray(v).convert('RGB');im.thumbnail((480,400));cv.paste(im,(j*480,k*430+25));dr.text((j*480+8,k*430+5),f'{e:.8g} deg '+('original'if k==0 else 'final guard'),fill='black')
cv.save(O/'final-guard-actual-montage0600.jpg',quality=91);print(rows)
