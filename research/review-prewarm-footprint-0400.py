"""Independent artifact pixel review; no app code or data changed."""
import hashlib,io,json,pathlib,zipfile
import numpy as np
from PIL import Image,ImageDraw
OUT=pathlib.Path('test-results/v077-review-0400'); OUT.mkdir(parents=True,exist_ok=True)
R={'scope':'Independent actual Chromium screenshot and exact stationary PNG review; no physical Safari claim','artifacts':{}}
spec={'prewarm':(18078883062,'24caf787d2c2a990a3a4a558653e0c237a2c1e15a69be798724a410d14acf525'),'initial-default-failed':(18080525063,'c7b7eb9f1d44fdc5b03beb6f4adc77b653e0a0344110936f2aad8c0d1ac36778'),'human-footprint-inventory':(18077414573,'7b51128b6ce638102714ae5df1a320e8624f3d05a3467fc8cb9eef378a408117')}
def sha(b):return hashlib.sha256(b).hexdigest()
def zip_open(name):
 aid,digest=spec[name];b=pathlib.Path('/tmp/v077-review-0400/'+str(aid)+'.zip').read_bytes();assert sha(b)==digest
 z=zipfile.ZipFile(io.BytesIO(b));q=z.read('receipt.json');r=json.loads(q);R['artifacts'][name]={'id':aid,'zipSha256':digest,'receiptSha256':sha(q),'files':z.namelist()}
 return z,r
def img(z,n):return Image.open(io.BytesIO(z.read(n))).convert('RGB')
def diff(a,b):
 aa=np.asarray(a,dtype=np.int16);bb=np.asarray(b,dtype=np.int16);assert aa.shape==bb.shape
 d=np.abs(aa-bb);m=np.any(d>0,axis=2)
 return {'size':list(a.size),'changedPixels':int(m.sum()),'changedChannels':int((d>0).sum()),'maxChannel':int(d.max()),'meanChannel':float(d.mean())}
def crop(im,r):
 x,y,w,h=r
 scale=im.width/390.;return im.crop((max(0,round(x*scale)),max(0,round(y*scale)),min(im.width,round((x+w)*scale)),min(im.height,round((y+h)*scale))))
z,p=zip_open('prewarm');assert p['complete'] and p['allPassed'] and len(p['rows'])==5
base=img(z,'trial-0-exact.png');rows=[]
for r in p['rows']:
 n=r['trial'];before=img(z,f'trial-{n}-before-idle.png');after=img(z,f'trial-{n}-after-idle.png');exact=img(z,f'trial-{n}-exact.png')
 row={'trial':n,'warm':r['warm'],'slow':r['slow'],'inputWall':r['inputWall'],'visibleWall':r['visibleWall'],'firstHighAfterUpMs':r['firstHighAfterUpMs'],'firstSliceMs':r['gate']['movingRows'][0]['slices'][0]['ms'],'prewarmMs':r['prewarm']['total'],'prewarmBytes':r['prewarm']['bytes'],'idleScreenDiff':diff(before,after),'idleCanvasDiff':diff(crop(before,r['plan'].get('rect',[0,0,r['ref']['w']/2,r['ref']['h']/2])),crop(after,r['plan'].get('rect',[0,0,r['ref']['w']/2,r['ref']['h']/2]))),'exactFinalDiff':diff(base,exact)}
 if r['intermediate']:
  held=img(z,f'trial-{n}-held.png');row['heldDiff']=diff(crop(after,r['plan'].get('rect',[0,0,r['ref']['w']/2,r['ref']['h']/2])),crop(held,r['plan'].get('rect',[0,0,r['ref']['w']/2,r['ref']['h']/2])));row['heldAngle']=r['intermediate']['state']['elev'];row['heldWaitMs']=r['intermediate']['holdMs'];row['heldStageMs']=next(x['ended']-x['started'] for x in r['gate']['movingRows'] if x['presented'])
  panels=[('Normal idle before swipe',crop(after,r['plan'].get('rect',[0,0,r['ref']['w']/2,r['ref']['h']/2]))),('Held trusted swipe: 34 degrees',crop(held,r['plan'].get('rect',[0,0,r['ref']['w']/2,r['ref']['h']/2]))),('Final 180 degrees (exact original PNG)',exact)]
  canvas=Image.new('RGB',(1230,750),'#e8edf3');d=ImageDraw.Draw(canvas)
  for j,(title,image) in enumerate(panels):
   image.thumbnail((396,690));x=j*410+7;y=36;canvas.paste(image,(x+(396-image.width)//2,y));d.text((x+4,10),title,fill='#111827')
  canvas.save(OUT/'prewarm-held-review.jpg',quality=90)
 rows.append(row)
R['prewarmRows']=rows
assert all(x['exactFinalDiff']['changedPixels']==0 for x in rows)
# Idle screenshot includes browser/UI, but the canvas area should remain intact.
R['idleAllExact']=all(x['idleCanvasDiff']['changedPixels']==0 for x in rows);R['warmIdleAllExact']=all(x['idleCanvasDiff']['changedPixels']==0 for x in rows if x['warm'])
R['heldActualChanged']=rows[-1]['heldDiff']['changedPixels']>0 and rows[-1]['heldAngle']==34
z2,r2=zip_open('initial-default-failed');R['initialDefaultFailure']={'profiles':r2.get('profiles'),'errors':r2.get('errors')}
# Keep only the actual partial evidence; don't promote incomplete run.
z3,r3=zip_open('human-footprint-inventory');assert r3['complete'] and r3['archiveMd5']=='33d585f34d76ece5bd90cd36f7f2a237'
R['humanFootprintInventory']={k:r3[k] for k in ['source','article','license','archiveSha256','humanSpecimen','files','complete']}
R['complete']=True
(OUT/'receipt.json').write_text(json.dumps(R,indent=2,ensure_ascii=False))
print('INDEPENDENT_PREWARM',json.dumps({'rows':rows,'idleAllExact':R['idleAllExact'],'heldActualChanged':R['heldActualChanged'],'artifacts':R['artifacts'],'defaultFailedProfileCount':len(r2.get('profiles',[])),'humanFiles':len(r3['files'])},ensure_ascii=False))
