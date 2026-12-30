"""Independently verify completed missing-view run using exact prior
selected fields and actual rig, all raw RGBA hashes and prior independent
runner repeat checks. Both research models, no physical-device claim."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
from PIL import Image,ImageDraw
D=Path('work1730');A=D/'visual-ci';P=Path('work1700');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(A/'receipt.json'));ref=json.load(open(P/'actual-partial-proof1700.json'));rig=json.load(open('work1630/rig-025-050-bones1630.json'));norm=json.load(open(P/'normal-proof1700.json'))
assert r['complete'] and not r['errors'] and not r['releaseReady'] and len(r['frames'])==3 and len(r['altFrames'])==6 and len(r['guards'])==1
def capture(fn,x):
 c=x['capture'];im=np.asarray(Image.open(A/fn).convert('RGBA'));assert im.shape==(c['h'],c['w'],4) and H(im[::-1].tobytes())==c['sha'] and c['err']==0
 return im
def actual(x):
 a,m=x['angle'],x['mode'];p=P/f'pose-{a:g}';q=json.load(open(p/f'{m}-split.json'));hi=np.fromfile(p/f'{m}-hi.bin','<f4');lo=np.fromfile(p/f'{m}-lo.bin','<f4');z=hi.astype(float)+lo.astype(float);assert np.all(lo.astype(float)-(z-hi.astype(float))==0)
 assert H(hi.tobytes())==x['highSHA']==q['highSHA'] and H(lo.tobytes())==x['lowSHA']==q['lowSHA'] and H(z.tobytes())==x['decodedSHA']==q['decodedSHA'] and x['indexSHA']==q['facesSHA']
 nn=next(y for y in norm['rows']if y['mode']==m and y['angle']==a);assert x['normalSHA']==nn['sha']
 y=x['r'];c=y['capture'];assert x['split'] and y['guard'] and y['guardInfo']['boneMatch'] and y['guardInfo']['boneMaxDiff']==0 and y['bones']==rig[str(a)] and len(y['visible'])==17 and y['draws']==[{'kind':'lat','mode':'dynamic','indexCount':1618872}] and c['pose']==a and not c['auto'] and not c['software'] and not c['webgl2']
 return {'mode':m,'angle':a,'view':x['view'],'rgbaSHA':c['sha'],'normalSHA':x['normalSHA'],'decodedSHA':x['decodedSHA'],'finishMs':c['finish'],'normalMs':x['normalMs'],'upload':x['upload'],'camera':y['camera']}
rows=[];imgs=[]
for j,x in enumerate(r['frames']):
 o=actual(x);imgs.append(capture(f'sequence-{j}.png',x['r']));rows.append(o)
 assert o['rgbaSHA']==next(y['rgbaSHA']for y in ref['frames']if y['mode']=='slide'and y['angle']==x['angle'])
assert rows[0]['rgbaSHA']==rows[2]['rgbaSHA']
alt=[];imlist=[]
for x in r['altFrames']:
 y=x['r'];m=x['mode'];a=x['angle'];view=x['view'];im=capture(f'{view}-{m}.png',y);imlist.append(im)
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
 t=Image.fromarray(i).convert('RGB');t.thumbnail((370,310));col,row=j%3*370,j//3*330;M.paste(t,(col,row+20));dr.text((col+5,row+3),f'{x["view"]} {x["mode"]}',fill='black')
M.save(D/'complete-alternate-montage1730.jpg',quality=86)
o={'scope':__doc__,'run':52711698266,'artifact':18223854156,'zipSHA':H((D/'actual-missing-ci.zip').read_bytes()),'rows':rows,'alternateViews':alt,'independentSlideFramesMatchPrevious':True,'slideReturnExact':True,'guardRGBA':g['a']['capture']['sha'],'guardEqualsStock':True,'dynamic':r['dynamic'],'releaseReady':False}
(D/'actual-missing-proof1730.json').write_text(json.dumps(o,indent=2));(D/'actual-missing-receipt1730.json.gz').write_bytes(gzip.compress((A/'receipt.json').read_bytes(),mtime=0));print({k:v for k,v in o.items()if k not in ['rows','alternateViews']});print([(x['mode'],x['view'],x.get('fixedVsSlidePixels'),x.get('fixedVsStockPixels'),x.get('slideVsStockPixels'))for x in alt])
