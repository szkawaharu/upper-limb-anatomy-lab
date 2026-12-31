"""Independent raw WebKit RGBA, source fields, normal hashes, 17 muscles and
rig pose, three matched views, repeat/return and unsupported-angle fallback.
This is not real iPhone/iPad or acceptance of rejected geometry."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,sys
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);source=sys.argv[2];fixed=sys.argv[3] if len(sys.argv)>3 else 'part90-fixed';H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(D/'receipt.json'));norm=json.load(open(D/'normal-proof.json'))
stock=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig={p['angle']:p['meta']['bones']for p in stock['poses']};assert stock['allPassed']
assert r['complete'] and not r['errors'] and not r['releaseReady'] and len(r['frames'])==4 and len(r['altFrames'])==6 and len(r['guards'])==1 and len(r['returns'])==2
def capture(n,y):
 c=y['capture'];im=np.asarray(Image.open(D/n).convert('RGBA'));assert im.shape==(c['h'],c['w'],4) and H(im[::-1].tobytes())==c['sha'] and c['err']==0
 return im
def actual(x):
 a,m=x['angle'],x['mode'];assert a==90
 p=Path('../grid1000')/(fixed if m=='fixed' else source);q=json.load(open(p/'receipt.json'));hi=np.fromfile(p/f'{m}-hi.bin','<f4');lo=np.fromfile(p/f'{m}-lo.bin','<f4');z=hi.astype(float)+lo.astype(float);assert np.all(lo.astype(float)-(z-hi.astype(float))==0)
 assert H(hi.tobytes())==x['highSHA']==q['highSHA'] and H(lo.tobytes())==x['lowSHA']==q['lowSHA'] and H(z.tobytes())==x['decodedSHA']==q['decodedSHA'] and x['indexSHA']==q['facesSHA']==H((p/f'{m}-faces.bin').read_bytes())
 assert x['normalSHA']==next(y['sha']for y in norm['rows']if y['mode']==m)
 y=x['r'];c=y['capture'];assert x['split'] and y['guard'] and y['guardInfo']['boneMatch'] and y['guardInfo']['boneMaxDiff']==0 and y['bones']==rig[a] and len(y['visible'])==17 and y['draws']==[{'kind':'lat','mode':'dynamic','indexCount':674910*3}] and c['pose']==a and not c['auto'] and not c['software'] and not c['webgl2']
 return {'mode':m,'angle':a,'view':x['view'],'rgbaSHA':c['sha'],'normalSHA':x['normalSHA'],'decodedSHA':x['decodedSHA'],'finishMs':c['finish'],'normalMs':x['normalMs'],'upload':x['upload'],'camera':y['camera']}
rows=[];ims=[]
for j,x in enumerate(r['frames']):
 rows.append(actual(x));ims.append(capture(f'sequence-{j}.png',x['r']))
for x in r['returns']:
 q=actual(x);capture('return-'+x['mode']+'.png',x['r']);initial=next(y for y in rows if y['mode']==x['mode']);assert initial['rgbaSHA']==q['rgbaSHA']
for x in rows:
 for y in rows:
  if x['mode']==y['mode']:assert x['rgbaSHA']==y['rgbaSHA']
alt=[];imlist=[]
for x in r['altFrames']:
 y=x['r'];m=x['mode'];a=x['angle'];view=x['view'];im=capture(f'{a:.12g}-{view}-{m}.png',y);imlist.append(im)
 if m!='stock':o=actual(x)
 else:
  assert y['bones']==rig[a] and len(y['visible'])==17 and not y['draws'] and y['capture']['pose']==a
  o={'mode':m,'angle':a,'view':view,'rgbaSHA':y['capture']['sha'],'finishMs':y['capture']['finish'],'camera':y['camera']}
 alt.append(o)
diff=lambda a,b:int(np.any(a!=b,axis=2).sum())
for j in range(0,6,3):
 assert alt[j]['camera']==alt[j+1]['camera']==alt[j+2]['camera']
 alt[j].update(fixedVsSlidePixels=diff(imlist[j],imlist[j+1]),fixedVsStockPixels=diff(imlist[j],imlist[j+2]));alt[j+1].update(slideVsStockPixels=diff(imlist[j+1],imlist[j+2]))
g=r['guards'][0];a=capture('guard.png',g['a']);b=capture('stockguard.png',g['b']);assert np.array_equal(a,b) and not g['a']['guard'] and not g['a']['draws'] and g['a']['capture']['pose']==60 and len(g['a']['visible'])==17
M=Image.new('RGB',(3*370,2*330),'white');dr=ImageDraw.Draw(M)
for j,(x,i) in enumerate(zip(alt,imlist)):
 t=Image.fromarray(i).convert('RGB');t.thumbnail((370,310));col,row=j%3*370,j//3*330;M.paste(t,(col,row+20));dr.text((col+5,row+3),f'{x["angle"]} {x["view"]} {x["mode"]}',fill='black')
M.save(D/'montage.jpg',quality=92)
lateral=diff(ims[0],ims[2]);assert rows[0]['camera']==rows[2]['camera']
o={'scope':__doc__,'slideModel':source,'rows':rows,'alternateViews':alt,'lateralFixedVsSlidePixels':lateral,'fixedReturnExact':True,'slideReturnExact':True,'guardRGBA':g['a']['capture']['sha'],'guardEqualsStock':True,'dynamic':r['dynamic'],'rawFramesVerified':14,'releaseReady':False}
(D/'actual-proof.json').write_text(json.dumps(o,indent=2));print({k:v for k,v in o.items()if k not in ['rows','alternateViews']});print([(x['mode'],x['view'],x.get('fixedVsSlidePixels'),x.get('fixedVsStockPixels'),x.get('slideVsStockPixels'))for x in alt])
