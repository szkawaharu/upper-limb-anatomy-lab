"""Raw native exact fast-coherent static and measured anchor diagnostic verification.
No continuous path, actual phone or release acceptance. Partial prior watchdog
artifact checked separately, not counted as complete views."""
from pathlib import Path
import json,hashlib,sys,numpy as np
from PIL import Image,ImageDraw
R=Path('research/20270101-1030');C=Path(sys.argv[1]);m=json.load(open(R/'fast-payload-manifest1030.json'));proof=json.load(open('research/20270101-1000/fastcoherent-cpu1000.json'));arts=json.load(open(C/'artifacts.json'));H=lambda b:hashlib.sha256(b).hexdigest()
states=['full-area','full-fast','sparse-area','sparse-fast'];rows=[];timing=[];anchors=[];pics=[];normalHashes=[]
for art in arts:
 g=art['group'];p=C/g;assert H((C/(g+'.zip')).read_bytes())==art['sha256'];q=json.load(open(p/'receipt.json'));assert q['complete'] and not q['errors']and q['boundaryCount']==20 and len(q['uploads'])==4
 assert q['browser']==('chromium'if g=='C'else'webkit')
 for a,r in zip(m['rows'],q['uploads']):
  assert all(r[k]==v for k,v in a.items());assert r['actualHighSHA']==a['highSHA']and r['actualLowSHA']==a['lowSHA']and r['actualFacesSHA']==a['facesSHA'] and r['maxNormalDelta']<=1e-6 and r['maxFastNormalDelta']<=1e-6
  if a.get('rebuildFast'):assert r['actualNormalSHA']==proof['fastNormalSHA']
  elif a.get('normal'):assert r['actualNormalSHA']==a['normalSHA']
  normalHashes.append(dict(group=g,mode=a['mode'],normalSHA=r['actualNormalSHA'],maxFastDelta=r['maxFastNormalDelta']))
 assert len(q['timing'])==60
 for mode in ['lip100135','sparse135','sparse135-fast']:
  t=[x for x in q['timing']if x['mode']==mode];assert len(t)==20
  timing.append(dict(group=g,browser=q['browser'],mode=mode,medianNormalMs=float(np.median([x['normalMs']for x in t])),medianCombinedMs=float(np.median([x['combinedMs']for x in t])),p90CombinedMs=float(np.quantile([x['combinedMs']for x in t],.9)),bytes=t[0]['positionNormalResidualBytes']+t[0]['indexBytes']))
 def raw(f,angle):
  c=f['capture'];z=(p/(f['name']+'.rgba')).read_bytes();assert H(z)==c['sha'] and len(z)==c['w']*c['h']*4 and c['err']==0 and not c['software']and not c['webgl2']
  key=str(float(angle)).removesuffix('.0');expected=m['rig'][key];assert all(np.max(np.abs(np.array(f['bones'][k][u])-np.array(v)))<=1e-12 for k,bone in expected.items()for u,v in bone.items())
  assert f['guard'] and len(f['visible'])==17 and f['fullPose']['elev']==angle and len(f['draws'])==1 and f['draws'][0]['kind']=='v59TrapUpper' and f['draws'][0]['linearNormal']==int(f['mode'].endswith('-fast'))
  return np.frombuffer(z,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
 for yaw in sorted({f['yaw']for f in q['frames']}):
  fs=[f for f in q['frames']if f['yaw']==yaw];assert len(fs)==9;ref=fs[0];idp={};npix={}
  for f in fs:
   im=raw(f,135);assert all(f[k]==ref[k]for k in ('camera','bones','fullPose','visible'))
   if f['pass']=='identifier':idp[f['mode']]=im
   elif f['pass']=='normal':npix[f['mode']]=im
   else:assert f['pass']=='return'and f['mode']=='full-fast' and np.array_equal(im,npix['full-fast'])
  pairs=[]
  for a,b in [('full-area','sparse-area'),('full-fast','sparse-fast'),('full-area','full-fast')]:
   d=np.abs(npix[a].astype('i2')-npix[b].astype('i2')).max(-1);pairs.append(dict(fromMode=a,toMode=b,identifierChanged=int(np.any(idp[a]!=idp[b],axis=-1).sum()),normalChangedGT8=int((d>8).sum()),normalChangedGT32=int((d>32).sum()),maxChannelChange=int(d.max())))
  rows.append(dict(group=g,browser=q['browser'],yaw=yaw,rawFrames=len(fs),pairs=pairs,exactReturn=True));pics.append((g,yaw,p))
 if q.get('anchorFrames'):
  ff=q['anchorFrames'];assert [f['angle']for f in ff]==[134.5,134.75,135,134.75,134.5];seen={}
  for f in ff:
   a=f['angle'];im=raw(f,a);assert f['mode']=='sparse-fast' and f['camera']==ff[0]['camera']
   h=f['capture']['sha'];assert a not in seen or seen[a]==h;seen[a]=h;anchors.append(dict(group=g,browser=q['browser'],angle=a,rawSHA=h,ownerRigExact=f['bones']['clavicle']==m['rig']['135']['clavicle'],all17=True,guard=True))
  assert len(set(seen.values()))==3
mont=Image.new('RGB',(300*4,270*len(pics)),'white');dr=ImageDraw.Draw(mont)
for i,(g,y,p)in enumerate(pics):
 for j,k in enumerate(states):
  im=Image.open(p/f'lip-{y}-{k}-normal.png').convert('RGB');im.thumbnail((298,245));mont.paste(im,(j*300+(300-im.width)//2,i*270+20));dr.text((j*300+3,i*270+3),f'{g} {y} | {k}',fill='black')
mont.thumbnail((1400,1800));mont.save(R/'fast-native-comparison1030.jpg',quality=84)
q=dict(scope=__doc__,artifacts=arts,views=rows,anchors=anchors,rawFrames=sum(x['rawFrames']for x in rows)+len(anchors),timing=timing,normalHashes=normalHashes,webkitComplete=len([x for x in rows if x['browser']=='webkit'])==4 and len([x for x in anchors if x['browser']=='webkit'])==5,chromiumComplete=len([x for x in rows if x['browser']=='chromium'])==4 and len([x for x in anchors if x['browser']=='chromium'])==5,releaseReady=False);(R/'fast-native-verification1030.json').write_text(json.dumps(q,indent=2))
print('raw',q['rawFrames'],'anchors',len(anchors),'WebKit',q['webkitComplete'],'Chromium',q['chromiumComplete'])
for r in rows:print(r['group'],r['yaw'],[(p['fromMode'],p['toMode'],p['identifierChanged'],p['normalChangedGT8'])for p in r['pairs']])
print('timing',timing)
