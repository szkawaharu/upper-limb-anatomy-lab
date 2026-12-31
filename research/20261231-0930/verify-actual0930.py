"""Independent actual WebKit RGBA, field/normal/index and rig identities,
3 matched views and supported return, fallback. Research only."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
from PIL import Image,ImageDraw
D=Path('render0930');A=D/'extracted';P=Path('work1730adaptexact');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(A/'receipt.json'));rig=json.load(open('work0700/repo/research/20261231-0930/rig-merged0930.json'));norm=json.load(open(D/'normal-proof-0930.json'));assert r['complete'] and not r['errors'] and not r['releaseReady'] and len(r['frames'])==12 and len(r['altFrames'])==12 and len(r['guards'])==1 and len(r['returns'])==2
def capture(fn,y):
 c=y['capture'];im=np.asarray(Image.open(A/fn).convert('RGBA'));assert im.shape==(c['h'],c['w'],4) and H(im[::-1].tobytes())==c['sha'] and c['err']==0
 return im
def actual(x):
 a,m=x['angle'],x['mode'];assert a in [1.25,1.2578125,1.265625,1.2734375,1.28125];p=Path('work1730adaptexact')/f'pose-{a:.12g}';q=json.load(open(p/f'{m}-split.json'));hi=np.fromfile(p/f'{m}-hi.bin','<f4');lo=np.fromfile(p/f'{m}-lo.bin','<f4');z=hi.astype(float)+lo.astype(float);assert np.all(lo.astype(float)-(z-hi.astype(float))==0)
 assert H(hi.tobytes())==x['highSHA']==q['highSHA'] and H(lo.tobytes())==x['lowSHA']==q['lowSHA'] and H(z.tobytes())==x['decodedSHA']==q['decodedSHA'] and x['indexSHA']==q['facesSHA']==H(Path('work0000renderfast/actual-display/lat.u32').read_bytes())
 assert x['normalSHA']==next(y['sha']for y in norm['rows']if y['mode']==m and y['angle']==a)
 y=x['r'];c=y['capture'];assert x['split'] and y['guard'] and y['guardInfo']['boneMatch'] and y['guardInfo']['boneMaxDiff']==0 and y['bones']==rig[str(a)] and len(y['visible'])==17 and y['draws']==[{'kind':'lat','mode':'dynamic','indexCount':569630*3}] and c['pose']==a and not c['auto'] and not c['software'] and not c['webgl2']
 return {'mode':m,'angle':a,'view':x['view'],'rgbaSHA':c['sha'],'normalSHA':x['normalSHA'],'decodedSHA':x['decodedSHA'],'finishMs':c['finish'],'normalMs':x['normalMs'],'upload':x['upload'],'camera':y['camera']}
rows=[];ims=[]
for j,x in enumerate(r['frames']):
 rows.append(actual(x));ims.append(capture(f'sequence-{j}.png',x['r']))
for x in r['returns']:
 q=actual(x);im=capture('return-'+x['mode']+'.png',x['r']);initial=next(y for y in rows if y['mode']==x['mode'] and y['angle']==x['angle']);assert initial['rgbaSHA']==q['rgbaSHA']
# Each .75 lateral frame matches prior independent runner byte for byte.
old=json.load(open('work0700/repo/research/20261231-0030/actual-fast0030-proof.json'))
for x in rows:
 if x['angle'] in [1.25,1.265625,1.28125]:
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
for j in range(0,12,3):
 assert alt[j]['camera']==alt[j+1]['camera']==alt[j+2]['camera']
 alt[j].update(fixedVsSlidePixels=diff(imlist[j],imlist[j+1]),fixedVsStockPixels=diff(imlist[j],imlist[j+2]));alt[j+1].update(slideVsStockPixels=diff(imlist[j+1],imlist[j+2]))
g=r['guards'][0];a=capture('guard.png',g['a']);b=capture('stockguard.png',g['b']);assert np.array_equal(a,b) and not g['a']['guard'] and not g['a']['draws']
# Full matched side-by-side montages, no visual qualification inferred.
for k,a0 in enumerate([1.2578125,1.2734375]):
    M=Image.new('RGB',(3*370,2*330),'white');dr=ImageDraw.Draw(M)
    for j,(x,i) in enumerate(zip(alt[6*k:6*k+6],imlist[6*k:6*k+6])):
        t=Image.fromarray(i).convert('RGB');t.thumbnail((370,310));col,row=j%3*370,j//3*330;M.paste(t,(col,row+20));dr.text((col+5,row+3),f'{x["angle"]} {x["view"]} {x["mode"]}',fill='black')
    M.save(D/f'actual-paired-mid0930-{a0}-montage.jpg',quality=88)
# Lateral pairs measured at first forward visit, not interpolation.
lat=[]
for a0 in [1.25,1.2578125,1.265625,1.2734375,1.28125]:
    j=next(j for j,x in enumerate(rows) if x['angle']==a0 and x['mode']=='fixed');k=next(j for j,x in enumerate(rows) if x['angle']==a0 and x['mode']=='slide')
    assert rows[j]['camera']==rows[k]['camera'];lat.append({'angle':a0,'fixedVsSlidePixels':diff(ims[j],ims[k])})
o={'scope':__doc__,'run':int(__import__('sys').argv[2]),'artifact':int(__import__('sys').argv[1]),'zipSHA':H((D/'actual-paired-mid-0930.zip').read_bytes()),'rows':rows,'alternateViews':alt,'lateralPairs':lat,'fixedReturnExact':True,'slideReturnExact':True,'guardRGBA':g['a']['capture']['sha'],'guardEqualsStock':True,'dynamic':r['dynamic'],'rawFramesVerified':28,'releaseReady':False}
(D/'actual-paired-mid0930-proof.json').write_text(json.dumps(o,indent=2));(D/'actual-paired-mid0930-receipt.json.gz').write_bytes(gzip.compress((A/'receipt.json').read_bytes(),mtime=0));print({k:v for k,v in o.items()if k not in ['rows','alternateViews']});print([(x['mode'],x['view'],x.get('fixedVsSlidePixels'),x.get('fixedVsStockPixels'),x.get('slideVsStockPixels'))for x in alt])
