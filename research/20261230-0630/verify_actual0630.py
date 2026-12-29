"""Independent exact source/actual WebGL1 image receipt verification."""
import numpy as np,json,hashlib
from PIL import Image,ImageDraw
from pathlib import Path as P
H=lambda b:hashlib.sha256(b).hexdigest()
D=P('work0630/actual');R=P('work0630/repo/research');O=P('work0630/results')
r=json.load(open(D/'receipt.json'));prior=json.load(open(R/'20261230-0530/dual-high-proof0530.json'));relative=json.load(open(R/'20261230-0530/corrected-dual-proof0530.json'));m=json.load(open(R/'20261230-0500/p90-native-high-pack0500.json'));lat={x['angle']:x['sha']for x in json.load(open(R/'20261230-0230/field-reference-hashes0200.json'))};trap=dict(zip(m['ranges'][0]['anglesReverse'],m['ranges'][0]['frameSHA']));manifest=json.load(open('/tmp/final-guard0600/corrected-manifest.json'));assert manifest==r['corrected']and r['complete']and not r['errors']and not r['releaseReady'];assert len(r['frames'])==8 and len(r['guards'])==3
def verify(f,c):
 a=np.asarray(Image.open(D/f).convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and not c['software']and not c['webgl2']and c['err']==0;return a
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return (R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];imgs={}
for fp,src in zip(r['frames'],r['poses']):
 e=fp['angle'];a,b=fp['base'],fp['corrected'];v=next(x for x in manifest['rows']if x['angle']==e);assert a['fullPose']==b['fullPose']==src['fullPose']and a['bones']==b['bones']==src['bones']and a['camera']==b['camera']and a['visible']==b['visible']==src['visible']and len(a['visible'])==17
 assert a['trapUpload']['position']==trap[e]==v['baseSHA'] and b['trapUpload']['position']==v['sha']==H((P('/tmp/final-guard0600')/v['file']).read_bytes())and a['trapUpload']['index']==b['trapUpload']['index']==m['faceSHA']and a['trapUpload']['indexExact']and b['trapUpload']['indexExact']
 assert a['gpu']==b['gpu']and a['gpu']['position']==lat[e]and a['trapCalls']['alloc']==b['trapCalls']['alloc']==3
 old=next((x for x in prior['rows']if x['angle']==e),None)
 if old:assert a['capture']['sha']==old['rgbaSHA']
 ai=verify(f'base-{e:.8g}.png',a['capture']);bi=verify(f'corrected-{e:.8g}.png',b['capture']);imgs[e]=(ai,bi)
 row={'angle':e,'baseSHA':a['capture']['sha'],'correctedSHA':b['capture']['sha'],'changedPixels':int(np.any(ai!=bi,axis=-1).sum()),'beigeROI':[int(beige(v)[155:235,320:450].sum())for v in (ai,bi)],'trapUpload':b['trapUpload'],'latUpload':b['gpu'],'baseFinishMs':a['capture']['finish'],'correctedFinishMs':b['capture']['finish']}
 rel=next((x for x in relative['rows']if x['angle']==e),None)
 if rel:row['priorRelativeSHA']=rel['correctedSHA'];row['priorRelativeBeigeROI']=rel['beigeROI'][1]
 if e==90:
  assert b['capture']['sha']==rel['correctedSHA']and b['trapUpload']['position']==rel['trapUpload']['position']
  q=np.load(R/'20261230-0330/shoulder-provenance0330.npz');pix=q['pixel'];ray=json.load(open(R/'20261230-0400/source-ray0400.json'))['rows'];src52=np.array([x['bone']=='clavicle'and x.get('neutralFirstCrossMm',1e5)<=20 for x in ray]);assert src52.sum()==52
  row['source52Beige']=[int(beige(v)[155:235,320:450][pix[:,0],pix[:,1]][src52].sum())for v in (ai,bi)]
 rows.append(row)
guards=[]
for g in r['guards']:
 e,pl=g['angle'],g['plane'];a,b=g['a'],g['b'];assert a['capture']['sha']==b['capture']['sha']and not a['trapMatch']and not a['runtimeReady']and not a['trapDraw'];assert np.array_equal(verify(f'guard-{e:.8g}-{pl:g}.png',a['capture']),verify(f'stock-{e:.8g}-{pl:g}.png',b['capture']));guards.append({'angle':e,'plane':pl,'sha':a['capture']['sha']})
out={'scope':__doc__,'ci':52616969778,'artifact':18185303800,'zipSHA':H(P('work0630/final-guard.zip').read_bytes()),'candidateSHA':manifest['candidateSHA'],'rows':rows,'guards':guards,'rgbaCount':22,'releaseReady':False};(O/'final-guard-actual-proof0630.json').write_text(json.dumps(out,indent=2))
cv=Image.new('RGB',(3*480,2*430),'white');dr=ImageDraw.Draw(cv)
for j,e in enumerate([87,88.5,90]):
 for k,v in enumerate(imgs[e]):
  im=Image.fromarray(v).convert('RGB');im.thumbnail((480,400));cv.paste(im,(j*480,k*430+25));dr.text((j*480+8,k*430+5),f'{e:g} deg '+('original'if k==0 else 'final guard'),fill='black')
cv.save(O/'final-guard-actual-montage0630.jpg',quality=91);print([(r['angle'],r['beigeROI'],r.get('source52Beige'),r['correctedFinishMs'])for r in rows])
