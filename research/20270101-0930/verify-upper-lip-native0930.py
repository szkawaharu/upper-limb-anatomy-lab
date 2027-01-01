"""Independently verify exact native actual135 local upper lip candidate
comparison. Same 17 muscles/rig/camera, exact raw high/low/index/normal upload
identities and raw capture hashes. Separate recutting effect from local shape
change; tip ownership and continuous physical-device validation remain distinct."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
D=Path('research/20270101-0930');C=Path(sys.argv[1]);arts=json.load(open(C/'artifacts.json'));m=json.load(open(D/'lip-payload-manifest0930.json'));H=lambda b:hashlib.sha256(b).hexdigest()
states=['raw-upper','refined-upper','lip050-upper','lip100-upper','middle-refined','middle-lip100'];rows=[];pics=[]
for art in arts:
 g=art['group'];p=C/g;assert 'sha256:'+H((C/(g+'.zip')).read_bytes())==art['digest'];q=json.load(open(p/'receipt.json'));assert q['complete']and not q['errors']and len(q['uploads'])==5
 for r in q['uploads']:
  a=next(x for x in m['rows']if x['kind']==r['kind'] and x['mode']==r['mode'])
  assert all(r[k]==v for k,v in a.items());assert r['actualHighSHA']==a['highSHA']and r['actualLowSHA']==a['lowSHA']and r['actualFacesSHA']==a['facesSHA']and r['actualNormalSHA']
 legend=q['legend'];upper=np.array(legend['muscle:right:v59TrapUpper']);mid=np.array(legend['muscle:right:v59TrapMiddle']);boneColors={k:v for k,v in legend.items()if k.startswith('bone:')}
 for yaw in sorted({f['yaw']for f in q['frames']}):
  fs=[f for f in q['frames']if f['yaw']==yaw];assert len(fs)==13;ref=fs[0];imgs={};normal={}
  for f in fs:
   c=f['capture'];raw=(p/(f['name']+'.rgba')).read_bytes();assert H(raw)==c['sha']and len(raw)==c['w']*c['h']*4
   for k in ['camera','bones','fullPose','visible']:assert f[k]==ref[k]
   assert f['bones']==m['rig']['135']and len(f['visible'])==17 and c['err']==0 and f['guard'] and f['fullPose']['elev']==135 and not c['software']and not c['webgl2']
   state=f['mode'];want=['v59TrapUpper','v59TrapMiddle']if state.startswith('middle-')else['v59TrapUpper'];assert sorted(d['kind']for d in f['draws'])==sorted(want)
   im=np.frombuffer(raw,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
   if f['pass']=='identifier':imgs[state]=im
   elif f['pass']=='normal':normal[state]=im
   else:assert f['pass']=='return'and state=='lip100-upper'and np.array_equal(im,normal[state])
  assert len(imgs)==len(normal)==6
  ids={k:np.all(v==upper,axis=-1)for k,v in imgs.items()};bones={}
  for k,v in imgs.items():
   b=np.zeros(v.shape[:2],bool)
   for col in boneColors.values():b|=np.all(v==np.array(col),axis=-1)
   bones[k]=b
  pairs=[]
  for a,b in [('raw-upper','refined-upper'),('refined-upper','lip050-upper'),('refined-upper','lip100-upper'),('middle-refined','middle-lip100')]:
   aa,bb=ids[a],ids[b];d=abs(normal[b].astype('i2')-normal[a].astype('i2')).max(-1)
   pairs.append(dict(fromMode=a,toMode=b,upperBefore=int(aa.sum()),upperAfter=int(bb.sum()),upperNew=int((bb&~aa).sum()),upperLost=int((aa&~bb).sum()),boneToUpper=int((bones[a]&bb).sum()),upperToBone=int((aa&bones[b]).sum()),exactNormalChanged=int((d>0).sum()),normalChangedGT8=int((d>8).sum()),normalChangedGT32=int((d>32).sum()),maxChannelChange=int(d.max())))
  rows.append(dict(yaw=yaw,group=g,verifiedRawFrames=13,exactReturn=True,pairs=pairs));pics.append((yaw,p))
mont=Image.new('RGB',(300*6,270*len(pics)),'white');dr=ImageDraw.Draw(mont)
for i,(yaw,p)in enumerate(pics):
 for j,state in enumerate(states):
  im=Image.open(p/f'lip-{yaw}-{state}-normal.png').convert('RGB');im.thumbnail((298,245));mont.paste(im,(300*j+(300-im.width)//2,270*i+20));dr.text((300*j+3,270*i+4),f'{yaw} | {state}',fill='black')
mont.save(C/'comparison.jpg',quality=86)
crop=Image.new('RGB',(300*4,220*2),'white');dr=ImageDraw.Draw(crop)
for i,(yaw,p)in enumerate((x for x in pics if x[0] in [0,315])):
 box=(0,240,210,390)if yaw==315 else (0,260,150,380)
 for j,state in enumerate(states[:4]):
  im=Image.open(p/f'lip-{yaw}-{state}-normal.png').convert('RGB').crop(box);im.thumbnail((295,196));crop.paste(im.resize((min(295,im.width*2),min(196,im.height*2))), (300*j+4,220*i+20));dr.text((300*j+4,220*i+4),f'{yaw} | {state}',fill='black')
crop.save(C/'lip-crop.jpg',quality=94)
r={'scope':__doc__,'run':53064474861,'artifacts':arts,'views':rows,'rawFrames':sum(x['verifiedRawFrames']for x in rows),'complete':len(rows)==4,'releaseReady':False};(D/'upper-lip-native-verification0930.json').write_text(json.dumps(r,indent=2))
for x in rows:print(x['yaw'],x['pairs'])
