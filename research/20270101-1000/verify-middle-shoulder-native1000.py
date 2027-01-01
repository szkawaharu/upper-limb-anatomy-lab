"""Same-body native upper fixed comparator plus middle-H2 trial exact
frame/mesh/rig verification. Quantify visible identifiers and shading;
do not infer correction or real physical-device acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
D=Path('research/20270101-1000');C=Path(sys.argv[1]);m=json.load(open(D/'middle-shoulder-payload-manifest1000.json'));arts=json.load(open(C/'artifacts.json'));H=lambda b:hashlib.sha256(b).hexdigest()
states=['upper-only','middle-original','middle-refined','middle-trial1','middle-trial2'];rows=[];pics=[]
for art in arts:
 g=art['group'];p=C/g;assert H((C/(g+'.zip')).read_bytes())==art['sha256'];q=json.load(open(p/'receipt.json'));assert q['complete']and not q['errors']and len(q['uploads'])==len(m['rows'])
 for r in q['uploads']:
  a=next(x for x in m['rows']if x['kind']==r['kind']and x['mode']==r['mode']);assert all(r[k]==v for k,v in a.items());assert r['actualHighSHA']==a['highSHA']and r['actualLowSHA']==a['lowSHA']and r['actualFacesSHA']==a['facesSHA']and r['actualNormalSHA']
 legend=q['legend'];mid=np.array(legend['muscle:right:v59TrapMiddle']);upper=np.array(legend['muscle:right:v59TrapUpper']);boneColors={k:v for k,v in legend.items()if k.startswith('bone:')};lut=np.zeros(1<<24,bool);c=np.array(list(boneColors.values()),'u4');lut[(c[:,0]<<16)|(c[:,1]<<8)|c[:,2]]=True
 for yaw in sorted({x['yaw']for x in q['frames']}):
  fs=[x for x in q['frames']if x['yaw']==yaw];assert len(fs)==11;ref=fs[0];imgs={};normal={}
  for f in fs:
   c=f['capture'];raw=(p/(f['name']+'.rgba')).read_bytes();assert H(raw)==c['sha']and len(raw)==c['w']*c['h']*4
   for k in ['camera','bones','fullPose','visible']:assert f[k]==ref[k]
   assert f['bones']==m['rig']['135']and len(f['visible'])==17 and c['err']==0 and f['guard'] and f['fullPose']['elev']==135 and not c['software'] and not c['webgl2']
   mode=f['mode'];want=['v59TrapUpper']if mode=='upper-only'else['v59TrapUpper','v59TrapMiddle'];assert sorted(x['kind']for x in f['draws'])==sorted(want)
   im=np.frombuffer(raw,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
   if f['pass']=='identifier':imgs[mode]=im
   elif f['pass']=='normal':normal[mode]=im
   else:assert f['pass']=='return'and mode=='middle-trial2'and np.array_equal(im,normal[mode])
  assert len(imgs)==len(normal)==len(states)
  masks={k:np.all(v==mid,axis=-1)for k,v in imgs.items()};ups={k:np.all(v==upper,axis=-1)for k,v in imgs.items()};bones={}
  for k,v in imgs.items():
   c=v.astype('u4');bones[k]=lut[(c[:,:,0]<<16)|(c[:,:,1]<<8)|c[:,:,2]]
  tests=[('upper-only','middle-original'),('middle-original','middle-refined'),('middle-refined','middle-trial1'),('middle-refined','middle-trial2')];pairs=[]
  for a,b in tests:
   aa,bb=masks[a],masks[b];d=abs(normal[b].astype('i2')-normal[a].astype('i2')).max(-1)
   pairs.append(dict(fromMode=a,toMode=b,midBefore=int(aa.sum()),midAfter=int(bb.sum()),midNew=int((bb&~aa).sum()),midLost=int((aa&~bb).sum()),boneToMid=int((bones[a]&bb).sum()),midToBone=int((aa&bones[b]).sum()),upperToMid=int((ups[a]&bb).sum()),midToUpper=int((aa&ups[b]).sum()),idChanged=int(np.any(imgs[a]!=imgs[b],axis=-1).sum()),normalChangedGT8=int((d>8).sum()),normalChangedGT32=int((d>32).sum()),maxChannelChange=int(d.max())))
  rows.append(dict(yaw=yaw,group=g,verifiedFrames=11,exactReturn=True,pairs=pairs));pics.append((g,yaw,p))
mont=Image.new('RGB',(300*len(states),270*len(pics)),'white');dr=ImageDraw.Draw(mont)
for i,(g,yaw,p)in enumerate(pics):
 for j,state in enumerate(states):
  im=Image.open(p/f'lip-{yaw}-{state}-normal.png').convert('RGB');im.thumbnail((298,245));mont.paste(im,(300*j+(300-im.width)//2,270*i+20));dr.text((300*j+3,270*i+4),f'{g} {yaw} | {state}',fill='black')
mont.save(C/'comparison.jpg',quality=88)
r=dict(scope=__doc__,run=53068223700,artifacts=arts,views=rows,rawFrames=sum(x['verifiedFrames']for x in rows),complete=len(rows)==4,releaseReady=False);(D/'middle-shoulder-native-verification1000.json').write_text(json.dumps(r,indent=2))
for x in rows:print(x['group'],x['yaw'],x['pairs'])
