from pathlib import Path as P
import json,hashlib,sys
import numpy as np
from PIL import Image,ImageDraw
H=lambda b:hashlib.sha256(b).hexdigest()
D=P(sys.argv[1]);R=P(sys.argv[2]);O=P(sys.argv[3]);O.mkdir(parents=True,exist_ok=True)
r=json.load(open(D/'receipt.json'));assert r['complete'] and not r['errors'] and not r['releaseReady']
p=json.load(open(R/'20261230-0500/p90-native-high-pack0500.json'));x=p['ranges'][0];trap=dict(zip(x['anglesReverse'],x['frameSHA']));lat={x['angle']:x['sha']for x in json.load(open(R/'20261230-0230/field-reference-hashes0200.json'))}
angles=[87,87.5,88,88.5,89,89.5,90,89.5,89,88.5,88,87.5,87];first={};rows=[]
def img(f,c):
 a=np.asarray(Image.open(D/f).convert('RGBA'));assert a.shape==(c['h'],c['w'],4)and H(a[::-1].tobytes())==c['sha'];assert not c['software'] and not c['webgl2'] and c['err']==0
 return a
for i,(e,q) in enumerate(zip(angles,r['frames'])):
 assert q['fullPose']['elev']==e and q['fullPose']['plane']==90 and len(q['visible'])==17 and q['capture']['visible']==q['visible']
 assert q['capture']['head']==22 and q['capture']['torso']==79 and q['capture']['neckParts']==6
 assert q['backend'].startswith('WebGL 1')and q['runtimeReady']and q['trapMatch']
 assert q['trapUpload']['position']==trap[e] and q['trapUpload']['index']==p['faceSHA'] and q['trapUpload']['indexExact']
 g=q['gpu'];assert g['position']==lat[e] and g['position']==g['typedPosition']and g['normal']==g['typedNormal']and g['index']==g['typedIndex']
 assert q['trapCalls']=={'alloc':3,'sub':2*(i+1)}and q['calls']=={'alloc':3,'data':3,'sub':2*(i+1)}
 assert all(v['angle']==e and v['faces']==375876 for v in q['trapDraw']) and all(v['angle']==e and v['mode']=='native' and v['count']==683934 for v in q['draws'])
 a=img('native-'+str(i)+'-'+str(e)+'.png',q['capture']);same=e in first
 if same:
  z=first[e];assert all(q[k]==z[k]for k in ['bones','camera','fullPose','visible','trapUpload','gpu']) and q['capture']['sha']==z['capture']['sha']
 else:first[e]=q
 rows.append({'angle':e,'rgbaSHA':q['capture']['sha'],'returnExact':same,'trapUpload':q['trapUpload'],'latUpload':g,'trapCalls':q['trapCalls'],'latCalls':q['calls'],'drawMs':[z['ms']for z in q['draws']],'finish':q['capture']['finish']})
guards=[]
for q,e,pl in zip(r['guards'],[86.5,88.1,88],[90,90,0]):
 a,b=q['r'],q['s'];assert not a['runtimeReady']and not a['trapMatch']and not a['trapDraw']and not a.get('gpu');assert all(a[k]==b[k]for k in ['bones','camera','fullPose','visible']);assert a['capture']['sha']==b['capture']['sha'];assert np.array_equal(img(f'guard-{e}-{pl}.png',a['capture']),img(f'stock-{e}-{pl}.png',b['capture']))
 guards.append({'angle':e,'plane':pl,'exact':True,'sha':a['capture']['sha']})
assert len(rows)==13 and len(guards)==3 and sum(x['returnExact']for x in rows)==6
out={'scope':'independent raw bottom-up RGBA and GPU upload proof, 2 original native muscles with 15 original stock muscles, seven discrete poses. Not new corrected track, continuous contact, operation speed or physical device acceptance.','ci':52605427480,'artifact':18180674926,'zipSHA':'84396ccad02f61e7a8c1a195fb4c92274edd07b36714da9305972f814b0e9984','rows':rows,'guards':guards,'rgbaCount':19,'releaseReady':False};(O/'dual-high-proof0530.json').write_text(json.dumps(out,indent=2))
canvas=Image.new('RGB',(3*500,460),'white');dr=ImageDraw.Draw(canvas)
for j,i in enumerate([0,3,6]):
 e=angles[i];im=Image.open(D/f'native-{i}-{e}.png').convert('RGB');im.thumbnail((500,420));canvas.paste(im,(j*500,26));dr.text((j*500+12,6),f'{e:g} degrees, two native muscles',fill='black')
canvas.save(O/'dual-high-montage0530.jpg',quality=92)
print('verified',len(rows),len(guards),sum(x['returnExact']for x in rows),'all rgba',out['rgbaCount'], 'finish', [q['finish']for q in rows])
