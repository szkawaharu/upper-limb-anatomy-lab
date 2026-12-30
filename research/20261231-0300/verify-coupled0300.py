"""Independent exact raw RGBA and same-body capture checks of 17 frames."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from PIL import Image,ImageDraw
D=Path('work0300');R=D/'actual-coupled';H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(R/'receipt.json'));old=json.load(gzip.open(D/'repo/research/20261231-0230/compare-receipt0230.json.gz'))
assert r['complete']and not r['errors']and not r['releaseReady']and len(r['frames'])==17
p=json.load(open(D/'stage/research/20261231-0300/rhomb-payload0300.json'));m=json.load(open('/tmp/rhomb-restore0300/rhomb-compare-manifest.json'));t=json.load(open(D/'payload/trap-compare-manifest.json'))
images=[]
for i,f in enumerate(r['frames']):
 im=np.array(Image.open(R/f'trap-compare-{i}.png').convert('RGBA'));assert im.shape==(620,740,4) and H(im[::-1].tobytes())==f['capture']['sha']and f['capture']['err']==0 and len(f['visible'])==17;images.append(im)
 expected=set()if f['mode']=='stock'or f['angle']==45 else ({'v59TrapUpper','v58RhomboidMinor'}if f['mode']=='coupled'else{'v59TrapUpper'})
 assert {x['kind']for x in f['draws']}==expected;assert all(x['angle']==f['angle'] and x['faces']==(t['faces']if x['kind']=='v59TrapUpper'else m['faces'])*3 for x in f['draws'])
for i in range(4):
 for j in (0,1):
  b=r['frames'][3*i+j];o=old['frames'][2*i+j];assert b['capture']['sha']==o['capture']['sha'],(i,j,b['capture']['sha'],o['capture']['sha'])
 for k in ('camera','fullPose','bones','visible'):
  assert r['frames'][3*i][k]==r['frames'][3*i+1][k]==r['frames'][3*i+2][k]
for i,j in [(0,14),(1,13),(2,12),(15,16)]:
 assert np.array_equal(images[i],images[j]);assert all(r['frames'][i][k]==r['frames'][j][k]for k in ('camera','fullPose','bones','visible'))
for u in r['uploads']:
 q=t if u['kind']=='v59TrapUpper'else m
 assert u['positionSHA']==next(x['positionSHA']for x in q['rows']if x['angle']==u['angle'])and u['indexSHA']==q['facesSHA']and u['indexExact']
assert len(r['uploads'])==4
rows=[]
for i in range(4):
 x,y,z=images[3*i:3*i+3];bg=x[30,700,:3].astype(int);fg=lambda d:np.any(np.abs(d[:,:,:3].astype(int)-bg)>4,axis=2)
 row={'angle':r['frames'][3*i]['angle'],'yaw':r['frames'][3*i]['yaw'],'historicalVsCoupledChangedPixels':int(np.any(y!=z,axis=2).sum()),'stockVsCoupledChangedPixels':int(np.any(x!=z,axis=2).sum()),'historicalToCoupledForegroundLost':int((fg(y)&~fg(z)).sum()),'added':int((fg(z)&~fg(y)).sum())}
 rows.append(row)
out={'scope':__doc__,'rows':rows,'all17Visible':True,'matchedPriorStockHistorical':True,'matchedRigCamera':True,'returnFallbackExact':True,'uploads':r['uploads'],'releaseReady':False}
(D/'results/coupled-actual0300-proof.json').write_text(json.dumps(out,indent=2));(D/'results/coupled-actual0300-receipt.json.gz').write_bytes(gzip.compress((R/'receipt.json').read_bytes(),mtime=0));print(rows)
im=Image.new('RGB',(900,580),'white');draw=ImageDraw.Draw(im)
for i,j in enumerate([0,6]):
 for k,name in enumerate(['stock','historical trap','coupled']):
  crop=Image.fromarray(images[j+k]).convert('RGB').crop((260,90,500,300)).resize((284,248));x=k*300;y=i*290;im.paste(crop,(x,y+24));draw.text((x+3,y+3),f'{30 if i==0 else 60} deg | {name}',fill='black')
im.save(D/'results/coupled-actual0300-crop.jpg',quality=88)
