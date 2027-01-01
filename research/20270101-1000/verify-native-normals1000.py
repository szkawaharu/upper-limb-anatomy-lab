"""Independent native render receipt verification: actual exact payload,
same rig/camera/all17 muscles and raw hashes, exact return. Browser-only
timings and pixel visibility/shading, no physical-device or release claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
R=Path('research/20270101-1000');C=Path(sys.argv[1]);kind=sys.argv[2];H=lambda b:hashlib.sha256(b).hexdigest()
assert kind in ('sparse','coherent')
m=json.load(open(R/('sparse-payload-manifest1000.json' if kind=='sparse' else 'angle-payload-manifest1000.json')))
arts=json.load(open(C/'artifacts.json'));states=['full','sparse','sparse-retained'] if kind=='sparse' else ['full-area','full-angle','full-coherent','sparse-area','sparse-angle','sparse-coherent'];retMode='full' if kind=='sparse' else 'full-coherent'
rows=[];timings=[];pics=[];normalProof=[]
for art in arts:
 g=art['group'];p=C/g;assert H((C/(g+'.zip')).read_bytes())==art['sha256'];q=json.load(open(p/'receipt.json'));assert q['complete']and not q['errors']and len(q['uploads'])==len(m['rows']);engine=q['browser'];assert engine==('chromium'if g=='C'else'webkit')
 for r in q['uploads']:
  a=next(x for x in m['rows']if x['kind']==r['kind']and x['mode']==r['mode']);assert all(r[k]==v for k,v in a.items())
  assert r['actualHighSHA']==a['highSHA']and r['actualLowSHA']==a['lowSHA']and r['actualFacesSHA']==a['facesSHA']
  if a.get('normal'):assert r['actualNormalSHA']==a['normalSHA']
  if kind=='sparse':assert r['maxNormalDelta']<=1e-6
  normalProof.append(dict(group=g,mode=a['mode'],normalSHA=r['actualNormalSHA'],maxNormalDelta=r.get('maxNormalDelta')))
 if kind=='sparse':
  tt=q['timing'];assert len(tt)==40
  for mode in ['lip100135','sparse135']:
   t=[x for x in tt if x['mode']==mode];assert len(t)==20
   timings.append(dict(group=g,browser=engine,mode=mode,frames=len(t),bytes=t[0]['positionNormalResidualBytes']+t[0]['indexBytes'],medianNormalMs=float(np.median([x['normalMs']for x in t])),medianUploadFinishMs=float(np.median([x['uploadFinishMs']for x in t])),medianCombinedMs=float(np.median([x['combinedMs']for x in t])),p90CombinedMs=float(np.quantile([x['combinedMs']for x in t],.9))))
 else:
  for t in q['independentNormals']:
   assert t['maxComponentDelta']<=1e-6 and len(t['samples'])==18
   timings.append(dict(group=g,browser=engine,mode=t['mode'],angleMs=float(np.median([x['ms']for x in t['samples']if x['mode']=='angle'])),areaMs=float(np.median([x['ms']for x in t['samples']if x['mode']=='area'])),maxComponentDelta=t['maxComponentDelta']))
 legend=q['legend'];upper=np.array(legend['muscle:right:v59TrapUpper']);boneColors={k:v for k,v in legend.items()if k.startswith('bone:')};lut=np.zeros(1<<24,bool);c=np.array(list(boneColors.values()),'u4');lut[(c[:,0]<<16)|(c[:,1]<<8)|c[:,2]]=True
 for yaw in sorted({f['yaw']for f in q['frames']}):
  fs=[f for f in q['frames']if f['yaw']==yaw];assert len(fs)==len(states)*2+1;ref=fs[0];imgs={};normal={}
  for f in fs:
   c=f['capture'];raw=(p/(f['name']+'.rgba')).read_bytes();assert H(raw)==c['sha']and len(raw)==c['w']*c['h']*4
   for k in ('camera','bones','fullPose','visible'):assert f[k]==ref[k]
   assert f['bones']==m['rig']['135']and len(f['visible'])==17 and c['err']==0 and f['guard']and f['fullPose']['elev']==135 and not c['software']and not c['webgl2']and len(f['draws'])==1 and f['draws'][0]['kind']=='v59TrapUpper'
   state=f['mode'];im=np.frombuffer(raw,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
   if kind=='coherent':assert f['draws'][0]['linearNormal']==int(state.endswith('-coherent'))
   if f['pass']=='identifier':imgs[state]=im
   elif f['pass']=='normal':normal[state]=im
   else:assert f['pass']=='return'and state==retMode and np.array_equal(im,normal[state])
  assert len(imgs)==len(normal)==len(states)
  ids={k:np.all(v==upper,axis=-1)for k,v in imgs.items()};bones={}
  for k,v in imgs.items():
   c=v.astype('u4');bones[k]=lut[(c[:,:,0]<<16)|(c[:,:,1]<<8)|c[:,:,2]]
  pairs=[]
  tests=[('full','sparse'),('full','sparse-retained')]if kind=='sparse'else [('full-area','sparse-area'),('full-angle','sparse-angle'),('full-coherent','sparse-coherent'),('full-area','full-angle'),('full-area','full-coherent')]
  for a,b in tests:
   aa,bb=ids[a],ids[b];d=abs(normal[b].astype('i2')-normal[a].astype('i2')).max(-1);pc=d[aa|bb]
   pairs.append(dict(fromMode=a,toMode=b,upperBefore=int(aa.sum()),upperAfter=int(bb.sum()),upperNew=int((bb&~aa).sum()),upperLost=int((aa&~bb).sum()),boneToUpper=int((bones[a]&bb).sum()),upperToBone=int((aa&bones[b]).sum()),identifierChanged=int(np.any(imgs[a]!=imgs[b],axis=-1).sum()),exactNormalChanged=int((d>0).sum()),normalChangedGT8=int((d>8).sum()),normalChangedGT32=int((d>32).sum()),maxChannelChange=int(d.max()),upperMeanChannelDelta=float(pc.mean()),upperP99ChannelDelta=float(np.quantile(pc,.99))))
  rows.append(dict(browser=engine,yaw=yaw,group=g,verifiedRawFrames=len(fs),exactReturn=True,pairs=pairs));pics.append((g,yaw,p))
mont=Image.new('RGB',(290*len(states),270*len(pics)),'white');dr=ImageDraw.Draw(mont)
for i,(g,yaw,p)in enumerate(pics):
 for j,state in enumerate(states):
  im=Image.open(p/f'lip-{yaw}-{state}-normal.png').convert('RGB');im.thumbnail((288,245));mont.paste(im,(290*j+(290-im.width)//2,270*i+20));dr.text((290*j+3,270*i+4),f'{g} {yaw} | {state}',fill='black')
mont.save(C/'comparison.jpg',quality=86)
r={'scope':__doc__,'kind':kind,'artifacts':arts,'views':rows,'normalProof':normalProof,'timings':timings,'rawFrames':sum(x['verifiedRawFrames']for x in rows),'complete':len(rows)==8,'releaseReady':False};(R/(kind+'-native-verification1000.json')).write_text(json.dumps(r,indent=2))
for x in rows:print(x['group'],x['yaw'],[(v['fromMode'],v['toMode'],v['identifierChanged'],v['normalChangedGT8'],v['maxChannelChange'])for v in x['pairs']])
print('timing',timings)
