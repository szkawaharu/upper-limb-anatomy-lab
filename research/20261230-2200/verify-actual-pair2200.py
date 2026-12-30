"""Independent actual WebKit RGBA, field/normal/index and rig identities,
3 matched views and supported return, fallback. Research only."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
from PIL import Image,ImageDraw
D=Path('work2200render');A=D/'visual-pair';P=Path('work1730adaptexact');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(A/'receipt.json'));rig=json.load(open('work2100advance/rig-merged2100.json'));norm=json.load(open(D/'normal-proof-pair2200.json'));assert r['complete'] and not r['errors'] and not r['releaseReady'] and len(r['frames'])==6 and len(r['altFrames'])==6 and len(r['guards'])==1 and len(r['returns'])==2
def capture(fn,y):
 c=y['capture'];im=np.asarray(Image.open(A/fn).convert('RGBA'));assert im.shape==(c['h'],c['w'],4) and H(im[::-1].tobytes())==c['sha'] and c['err']==0
 return im
def actual(x):
 a,m=x['angle'],x['mode'];assert a in [1.125,1.1875];p={.75:P/('joint-pose-0.75' if m=='fixed'else'finalslide-pose-0.75'),.828125:Path('work1930mid/prism-pose-0.828125'),.84375:Path('work1900higher/tent-pose-0.84375'),.875:Path('work1930bonefix875/prism-pose-0.875'),.9375:Path('work1930bonefix9375/prism-pose-0.9375'),1.0546875:Path('work2100a1_0546875/prism-pose-1.0546875'),1.1875:Path('work2130higher/prism-pose-1.1875'if m=='fixed'else'work2130bonefix/prism-pose-1.1875'),1.125:Path('work2100forward/prism-pose-1.125' if m=='fixed'else'work2100forwardfix/prism-pose-1.125'),1.0625:Path('work2000bonefix106/prism-pose-1.0625'),.8125:Path('work1830vertex/tent-pose-0.8125')}[a];q=json.load(open(p/f'{m}-split.json'));hi=np.fromfile(p/f'{m}-hi.bin','<f4');lo=np.fromfile(p/f'{m}-lo.bin','<f4');z=hi.astype(float)+lo.astype(float);assert np.all(lo.astype(float)-(z-hi.astype(float))==0)
 assert H(hi.tobytes())==x['highSHA']==q['highSHA'] and H(lo.tobytes())==x['lowSHA']==q['lowSHA'] and H(z.tobytes())==x['decodedSHA']==q['decodedSHA'] and x['indexSHA']==q['facesSHA']==H((P/'faces.u32').read_bytes())
 assert x['normalSHA']==next(y['sha']for y in norm['rows']if y['mode']==m and y['angle']==a)
 y=x['r'];c=y['capture'];assert x['split'] and y['guard'] and y['guardInfo']['boneMatch'] and y['guardInfo']['boneMaxDiff']==0 and y['bones']==rig[str(a)] and len(y['visible'])==17 and y['draws']==[{'kind':'lat','mode':'dynamic','indexCount':569630*3}] and c['pose']==a and not c['auto'] and not c['software'] and not c['webgl2']
 return {'mode':m,'angle':a,'view':x['view'],'rgbaSHA':c['sha'],'normalSHA':x['normalSHA'],'decodedSHA':x['decodedSHA'],'finishMs':c['finish'],'normalMs':x['normalMs'],'upload':x['upload'],'camera':y['camera']}
rows=[];ims=[]
for j,x in enumerate(r['frames']):
 rows.append(actual(x));ims.append(capture(f'sequence-{j}.png',x['r']))
for x in r['returns']:
 q=actual(x);im=capture('return-'+x['mode']+'.png',x['r']);initial=next(y for y in rows if y['mode']==x['mode'] and y['angle']==x['angle']);assert initial['rgbaSHA']==q['rgbaSHA']
# Each .75 lateral frame matches prior independent runner byte for byte.
old=json.load(open('work2130render/actual-forward-proof2000.json'))
for x in rows:
 if x['angle']==1.125:
  assert x['rgbaSHA']==next(y['rgbaSHA'] for y in old['rows'] if y['mode']==x['mode'] and y['angle']==x['angle'])
for x in rows:
 for y in rows:
  if x['mode']==y['mode'] and x['angle']==y['angle']:assert x['rgbaSHA']==y['rgbaSHA']
alt=[];imlist=[]
for x in r['altFrames']:
 y=x['r'];m=x['mode'];a=x['angle'];view=x['view'];im=capture(f'{a:.12g}-{view}-{m}.png',y);imlist.append(im)
 if m!='stock':o=actual(x)
 else:
  assert y['bones']==rig[str(a)] and len(y['visible'])==17 and not y['draws'] and y['capture']['pose']==a
  o={'mode':m,'angle':a,'view':view,'rgbaSHA':y['capture']['sha'],'finishMs':y['capture']['finish'],'camera':y['camera']}
 alt.append(o)
diff=lambda a,b:int(np.any(a!=b,axis=2).sum())
for j in [0,3]:
 assert alt[j]['camera']==alt[j+1]['camera']==alt[j+2]['camera']
 alt[j].update(fixedVsSlidePixels=diff(imlist[j],imlist[j+1]),fixedVsStockPixels=diff(imlist[j],imlist[j+2]));alt[j+1].update(slideVsStockPixels=diff(imlist[j+1],imlist[j+2]))
g=r['guards'][0];a=capture('guard.png',g['a']);b=capture('stockguard.png',g['b']);assert np.array_equal(a,b) and not g['a']['guard'] and not g['a']['draws']
M=Image.new('RGB',(3*370,2*330),'white');dr=ImageDraw.Draw(M)
for j,(x,i)in enumerate(zip(alt,imlist)):
 t=Image.fromarray(i).convert('RGB');t.thumbnail((370,310));col,row=j%3*370,j//3*330;M.paste(t,(col,row+20));dr.text((col+5,row+3),f'{x["angle"]} {x["view"]} {x["mode"]}',fill='black')

M.save(D/'actual-pair-montage2200.jpg',quality=86)
o={'scope':__doc__,'run':int(__import__('sys').argv[2]),'artifact':int(__import__('sys').argv[1]),'zipSHA':H((D/'actual-pair.zip').read_bytes()),'rows':rows,'alternateViews':alt,'lateralFixedVsSlidePixels':diff(ims[1],ims[4]),'fixedReturnExact':True,'slideReturnExact':True,'guardRGBA':g['a']['capture']['sha'],'guardEqualsStock':True,'dynamic':r['dynamic'],'rawFramesVerified':16,'releaseReady':False}
(D/'actual-pair-proof2200.json').write_text(json.dumps(o,indent=2));(D/'actual-pair-receipt2200.json.gz').write_bytes(gzip.compress((A/'receipt.json').read_bytes(),mtime=0));print({k:v for k,v in o.items()if k not in ['rows','alternateViews']});print([(x['mode'],x['view'],x.get('fixedVsSlidePixels'),x.get('fixedVsStockPixels'),x.get('slideVsStockPixels'))for x in alt])
