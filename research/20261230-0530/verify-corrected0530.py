from pathlib import Path as P
import json,hashlib,numpy as np
from PIL import Image,ImageDraw
H=lambda b:hashlib.sha256(b).hexdigest()
D=P('corrected0530');R=P('repo/research');O=P('stage/research/20261230-0530')
r=json.load(open(D/'receipt.json'));old=json.load(open('stockreceipt0530.json'));prior=json.load(open(O/'dual-high-proof0530.json'));assert r['complete'] and not r['errors'] and not r['releaseReady']
lat={x['angle']:x['sha']for x in json.load(open(R/'20261230-0230/field-reference-hashes0200.json'))};m=json.load(open(R/'20261230-0500/p90-native-high-pack0500.json'));trap=dict(zip(m['ranges'][0]['anglesReverse'],m['ranges'][0]['frameSHA']))
z=np.load('/tmp/ramp0530.npz');p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');by={};A=p['anglesDeg'];B=p['nodesWorldFloat32'];B[:,z['index']]=z['position'];rows=[];imgs={}
def verify(f,c):
 a=np.asarray(Image.open(D/f).convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and not c['software']and not c['webgl2']and c['err']==0;return a
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
for i,fp in enumerate(r['frames']):
 e=fp['angle'];a,b=fp['base'],fp['corrected'];assert a['fullPose']==b['fullPose'] and a['bones']==b['bones'] and a['camera']==b['camera'] and len(a['visible'])==17 and a['visible']==b['visible']
 assert a['trapUpload']['position']==trap[e] and b['trapUpload']['position']==H(B[np.searchsorted(A,e)].tobytes()) and a['trapUpload']['index']==b['trapUpload']['index']==m['faceSHA'] and a['trapUpload']['indexExact'] and b['trapUpload']['indexExact']
 assert a['gpu']==b['gpu'] and a['gpu']['position']==lat[e] and a['capture']['sha']==next(x['rgbaSHA']for x in prior['rows']if x['angle']==e)
 assert a['trapCalls']['alloc']==b['trapCalls']['alloc']==3
 ai=verify(f'base-{e:g}.png',a['capture']);bi=verify(f'corrected-{e:g}.png',b['capture']);imgs[e]=(ai,bi);assert np.array_equal(ai,bi) if e==87 else True
 z0={'angle':e,'baseSHA':a['capture']['sha'],'correctedSHA':b['capture']['sha'],'changedPixels':int(np.any(ai!=bi,axis=-1).sum()),'beigeROI':[int(beige(v)[155:235,320:450].sum())for v in (ai,bi)],'trapUpload':b['trapUpload'],'latUpload':b['gpu'],'baseFinishMs':a['capture']['finish'],'correctedFinishMs':b['capture']['finish']}
 if e==90:
  q0=np.load(R/'20261230-0330/shoulder-provenance0330.npz');pix=q0['pixel'];ray=json.load(open(R/'20261230-0400/source-ray0400.json'))['rows'];src52=np.array([x['bone']=='clavicle' and x.get('neutralFirstCrossMm',1e5)<=20 for x in ray]);src73=np.array([x['bone']=='clavicle' and x['neutralRayCrossings']>0 for x in ray]);assert src52.sum()==52 and src73.sum()==73
  z0['source52Beige']=[int(beige(v)[155:235,320:450][pix[:,0],pix[:,1]][src52].sum())for v in (ai,bi)];z0['source73Beige']=[int(beige(v)[155:235,320:450][pix[:,0],pix[:,1]][src73].sum())for v in (ai,bi)]
 rows.append(z0);source=r['poses'][i];assert source['bones']==a['bones']and source['fullPose']==a['fullPose']and len(source['rows'])==17
 for s in source['rows']:
  for k in ['rest','faces','positions']:
   v=(D/'stock'/s[k]['file']).read_bytes();assert H(v)==s[k]['sha']and len(v)==s[k]['bytes']
   if e==90:oldrow=next(x for x in old['poses'][-1]['rows']if x['id']==s['id']);assert oldrow[k]['sha']==s[k]['sha'],(s['id'],k)
  ident=(s['rest']['sha'],s['faces']['sha']);assert s['id']not in by or by[s['id']]==ident;by[s['id']]=ident
guards=[]
for g in r['guards']:
 e,pl=g['angle'],g['plane'];a,b=g['a'],g['b'];assert a['capture']['sha']==b['capture']['sha']and not a['trapMatch']and not a['runtimeReady']and not a['trapDraw'];assert np.array_equal(verify(f'guard-{e:g}-{pl:g}.png',a['capture']),verify(f'stock-{e:g}-{pl:g}.png',b['capture']));guards.append({'angle':e,'plane':pl,'sha':a['capture']['sha']})
out={'scope':'Original WebGL1 corrected versus original two native muscles; exact same-body images/CPU neighbor source and SHA match 90 with earlier independent source. No continuous or physical certification. 90 source pixel mask is same camera/rig but other muscle context differs from previous four-native image.','ci':52608921535,'artifact':18182356654,'zipSHA':'0a8450f86310f5ff18c2b0337566b4fb8adf9df39cf2d4a964aa4b6a4d6ea560','rows':rows,'guards':guards,'sourceFilesVerified':7*17*3,'rgbaCount':20,'releaseReady':False}
(O/'corrected-dual-proof0530.json').write_text(json.dumps(out,indent=2));cv=Image.new('RGB',(3*480,2*430),'white');dr=ImageDraw.Draw(cv)
for j,e in enumerate([87,88.5,90]):
 for k,v in enumerate(imgs[e]):
  im=Image.fromarray(v).convert('RGB');im.thumbnail((480,400));cv.paste(im,(j*480,k*430+25));dr.text((j*480+8,k*430+5),f'{e:g} deg '+('original'if k==0 else 'corrected'),fill='black')
cv.save(O/'corrected-dual-montage0530.jpg',quality=91);print(rows)
