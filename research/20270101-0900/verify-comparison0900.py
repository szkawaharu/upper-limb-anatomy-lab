"""Native WebKit four-state measured135 comparison, independently verify
raw render hashes, exact payload buffers, camera and rig; report observed ID
pixel coverage only. No clinical, actual-device or release acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
D=Path('research/20270101-0900');C=Path(sys.argv[1]);artifact=json.load(open(C/'artifacts.json'));scope=json.load(open('research/20270101-0830/full-lat135-payload-manifest0830.json'));sr=json.load(open('research/20270101-0830/serratus135-source-map-receipt0830.json'))
H=lambda b:hashlib.sha256(b).hexdigest()
states=['stock','serratus-only','lat-only','both'];views=[];montages=[]
for art in artifact:
 if art['group'] not in ['A','B','C']:continue
 g=art['group'];p=C/g;assert 'sha256:'+H((C/(g+'.zip')).read_bytes())==art['digest']
 q=json.load(open(p/'receipt.json'));assert q['complete'] and not q['errors'] and q['manifest']['poses']==scope['poses'] and q['manifest']['rows']==scope['rows'] and q['manifest']['sourceParentCoverage']==227978
 row=q['manifest']['serratus'];u=q['dynamic']['serratus'];assert row['decodedSHA']==sr['hashes']['mapped-decoded.bin'] and row['highSHA']==u['actualHighSHA']==sr['hashes']['mapped-hi.bin'] and row['lowSHA']==u['actualLowSHA']==sr['hashes']['mapped-lo.bin'] and row['fSHA']==u['actualIndexSHA']==sr['hashes']['cut-faces.bin'];assert u['actualNormalSHA']
 for key in ['highSHA','lowSHA','decodedSHA']:assert q['initialLATUpload'][key]==scope['rows'][0][key]
 assert q['initialLATUpload']['indexSHA']==scope['rows'][0]['fSHA']
 for name,f in q['guards'].items():
  ca=f['capture'];raw=(p/('unsupported-'+name+'.rgba')).read_bytes();assert H(raw)==ca['sha'] and len(raw)==ca['w']*ca['h']*4 and not f['guard'] and not f['draws'] and ca['pose']==60
 assert q['guards']['stock']['capture']['sha']==q['guards']['dynamic']['capture']['sha']
 colors=q['legend'];lat=np.array(colors['muscle:right:v59Lat']);ser=np.array(colors['muscle:right:v58Serratus']);bonecolors=[np.array(v)for k,v in colors.items()if k.startswith('bone:')]
 for view in sorted(set(f['view']for f in q['frames'])):
  fs=[f for f in q['frames']if f['view']==view];assert len(fs)==9;ref=fs[0]['r'];imgs={};normal={}
  for f in fs:
   r=f['r'];c=r['capture'];assert r['camera']==ref['camera'] and r['bones']==ref['bones'] and r['fullPose']==ref['fullPose'] and r['visible']==ref['visible'] and len(r['visible'])==17 and r['guard'] and r['guardInfo']['boneMatch'] and r['guardInfo']['boneMaxDiff']==0 and c['err']==0 and c['pose']==c['requested']==135
   state=f['state'];pas=f['pass'];draws={d['kind']:d['indexCount']for d in r['draws']};assert set(draws)==({'lat','serratus'}if state=='both'else {'lat'}if state=='lat-only'else {'serratus'}if state=='serratus-only'else set());assert all(v==3*(scope['rows'][0]['faces']if k=='lat'else row['faces']) for k,v in draws.items())
   name=view+'-'+state+'-'+pas;raw=(p/(name+'.rgba')).read_bytes();assert H(raw)==c['sha'] and len(raw)==c['w']*c['h']*4
   im=np.frombuffer(raw,np.uint8).reshape(c['h'],c['w'],4)[:,:,:3]
   if pas=='id':imgs[state]=im
   elif pas=='normal':normal[state]=im
   else:assert pas=='return' and state=='both' and np.array_equal(im,normal['both'])
  assert set(imgs)==set(states) and set(normal)==set(states)
  masks={}
  for state,im in imgs.items():
   b=np.zeros(im.shape[:2],bool)
   for col in bonecolors:b|=np.all(im==col,axis=-1)
   masks[state]={'bone':b,'lat':np.all(im==lat,axis=-1),'serratus':np.all(im==ser,axis=-1)}
  trans={}
  for a,b in [('stock','lat-only'),('stock','serratus-only'),('lat-only','both'),('serratus-only','both'),('stock','both')]:
   A,B=masks[a],masks[b]
   trans[a+'→'+b]={'boneToLAT':int((A['bone']&B['lat']).sum()),'boneToSerratus':int((A['bone']&B['serratus']).sum()),'LATtoBone':int((A['lat']&B['bone']).sum()),'serratusToBone':int((A['serratus']&B['bone']).sum()),'netBonePixels':int(B['bone'].sum()-A['bone'].sum()),'normalChangedPixels':int(np.any(normal[a]!=normal[b],axis=-1).sum())}
  v={'group':g,'view':view,'rawFrames':len(fs),'cameraRigPose17MusclesMatched':True,'candidateExactReturn':True,'idExactPixels':{state:{k:int(v.sum())for k,v in m.items()}for state,m in masks.items()},'transitions':trans}
  views.append(v);montages.append((view,p))
mont=Image.new('RGB',(400*4,365*len(montages)),'white');draw=ImageDraw.Draw(mont)
for i,(view,p) in enumerate(montages):
 for j,state in enumerate(states):
  im=Image.open(p/(view+'-'+state+'-normal.png')).convert('RGB');im.thumbnail((396,335));mont.paste(im,(400*j+(400-im.width)//2,365*i+25));draw.text((400*j+4,365*i+4),view+' | '+state,fill='black')
mont.save(C/'comparison.jpg',quality=86)
result={'scope':__doc__,'workflowRun':53059840742,'artifacts':artifact,'views':views,'rawFrames':sum(x['rawFrames'] for x in views),'negativeGuardFrames':2*len({x['group']for x in views}),'complete':len(views)==6,'releaseReady':False}
(D/'samebody-visual-verification0900.json').write_text(json.dumps(result,indent=2))
for v in views:print(v['view'],v['idExactPixels'],v['transitions']['lat-only→both'])
