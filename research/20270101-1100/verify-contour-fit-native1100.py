"""Same-body exact native buffers and raw RGBA frame comparison, including
bone-to-posterior and posterior-to-bone transition at each view, not an
acceptance threshold or proof of physical-device appearance."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
D=Path('research/20270101-1100');C=Path(sys.argv[1]);m=json.load(open(D/'contour-fit-native-manifest1100.json'));arts=json.load(open(C/'artifacts.json'));H=lambda b:hashlib.sha256(b).hexdigest();states=['stock135','clear135'];rows=[];pics=[]
for art in arts:
 g=str(art['group']);p=C/g;assert H((C/(g+'.zip')).read_bytes())==art['sha256'];q=json.load(open(p/'receipt.json'));assert q['complete']and not q['errors']and len(q['uploads'])==len(m['rows'])
 for r in q['uploads']:
  a=next(x for x in m['rows']if x['kind']==r['kind']and x['mode']==r['mode']);assert all(r[k]==v for k,v in a.items());assert r['actualHighSHA']==a['highSHA']and r['actualLowSHA']==a['lowSHA']and r['actualFacesSHA']==a['facesSHA']and r['actualNormalSHA']
 legend=q['legend'];post=np.array(legend['muscle:right:v60DeltPost']);mid=np.array(legend['muscle:right:v60DeltMid']);boneColors={k:v for k,v in legend.items()if k.startswith('bone:')};lut=np.zeros(1<<24,bool);c=np.array(list(boneColors.values()),'u4');lut[(c[:,0]<<16)|(c[:,1]<<8)|c[:,2]]=True
 for yaw in sorted({x['yaw']for x in q['frames']}):
  fs=[x for x in q['frames']if x['yaw']==yaw];assert len(fs)==5;ref=fs[0];imgs={};normal={}
  for f in fs:
   c=f['capture'];raw=(p/(f['name']+'.rgba')).read_bytes();assert H(raw)==c['sha']and len(raw)==c['w']*c['h']*4
   for k in ['camera','bones','fullPose','visible']:assert f[k]==ref[k]
   assert f['bones']==m['rig']['135']and len(f['visible'])==17 and c['err']==0 and f['guard'] and f['fullPose']['elev']==135 and not c['software'] and not c['webgl2']
   mode=f['mode'];want=['v59TrapUpper','v59TrapMiddle']if mode=='stock135'else['v59TrapUpper','v59TrapMiddle','v60DeltMid','v60DeltPost'];assert sorted(x['kind']for x in f['draws'])==sorted(want)
   im=np.frombuffer(raw,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
   if f['pass']=='identifier':imgs[mode]=im
   elif f['pass']=='normal':normal[mode]=im
   else:assert f['pass']=='return'and mode=='clear135'and np.array_equal(im,normal[mode])
  assert len(imgs)==len(normal)==len(states);a,b=states;d=abs(normal[b].astype('i2')-normal[a].astype('i2')).max(-1);bones={}
  for k,v in imgs.items():
   c=v.astype('u4');bones[k]=lut[(c[:,:,0]<<16)|(c[:,:,1]<<8)|c[:,:,2]]
  oldr=json.load(__import__('gzip').open(D/f'posterior-native-{yaw}-receipt1100.json.gz'))
  oldStock=next(f for f in oldr['frames']if f['mode']=='stock135'and f['pass']=='normal')
  newStock=next(f for f in fs if f['mode']=='stock135'and f['pass']=='normal')
  sameStockRawHash=oldStock['capture']['sha']==newStock['capture']['sha']
  q0={}
  for label,color in [('posterior',post),('middle',mid)]:
   aa=np.all(imgs[a]==color,axis=-1);bb=np.all(imgs[b]==color,axis=-1)
   q0[label]=dict(before=int(aa.sum()),after=int(bb.sum()),boneToMuscle=int((bones[a]&bb).sum()),muscleToBone=int((aa&bones[b]).sum()),new=int((bb&~aa).sum()),lost=int((aa&~bb).sum()))
  rows.append(dict(yaw=yaw,group=g,verifiedFrames=5,exactReturn=True,stockComparatorSamePriorNativeHash=sameStockRawHash,**q0,boneBefore=int(bones[a].sum()),boneAfter=int(bones[b].sum()),idChanged=int(np.any(imgs[a]!=imgs[b],axis=-1).sum()),normalChangedGT8=int((d>8).sum())));pics.append((g,yaw,p))
mont=Image.new('RGB',(320*len(states),300*len(pics)),'white');dr=ImageDraw.Draw(mont)
for i,(g,yaw,p)in enumerate(sorted(pics,key=lambda p:p[1])):
 for j,state in enumerate(states):
  im=Image.open(p/f'lip-{yaw}-{state}-normal.png').convert('RGB');im.thumbnail((318,275));mont.paste(im,(320*j+(320-im.width)//2,300*i+20));dr.text((320*j+3,300*i+4),f'{yaw} degrees view | {state}',fill='black')
mont.save(C/'comparison.jpg',quality=90)
r=dict(scope=__doc__,artifacts=arts,views=rows,rawFrames=sum(x['verifiedFrames']for x in rows),complete=len(rows)==3,releaseReady=False);(D/'contour-fit-native-verification1100.json').write_text(json.dumps(r,indent=2));print(rows)
