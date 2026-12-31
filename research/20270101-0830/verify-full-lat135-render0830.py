"""Verify downloaded CI raw pixel hashes and matching camera/rig; inspect separate views.
Silhouette pixel changes are diagnostic, not anatomy or motion acceptance."""
from pathlib import Path
import json, hashlib,numpy as np
from PIL import Image,ImageDraw
D=Path('research/20270101-0830'); C=Path('../grid0830/ci')
S=lambda b:hashlib.sha256(b).hexdigest()
expected=['a693f00e83e809febadebda809c39f3b880438ad145db6cb4a8b49f9c5021ac0','308c054808cb88b17958b071269a4f8bb4d5e57a82cb00faa329ff657d5b1525']
rows=[]; montage=Image.new('RGB',(740*2,330*4),'white');draw=ImageDraw.Draw(montage)
for i in [0,1]:
 p=C/str(i);r=json.load(open(p/'receipt.json'));assert S((C/f'{i}.zip').read_bytes())==expected[i];assert r['complete'] and not r['errors']; assert r['manifest']==json.load(open(D/'full-lat135-payload-manifest0830.json'))
 legend=r['legend'];lat=np.array(legend['muscle:right:v59Lat']);bones=[np.array(v) for k,v in legend.items() if k.startswith('bone:')]
 for yaw in sorted(set(f['yaw']for f in r['frames'])):
  fr=[f for f in r['frames'] if f['yaw']==yaw];r0=fr[0]['r'];assert len(fr)==5
  imgs={}
  for f in fr:
   q=f['r'];ca=q['capture'];assert q['camera']==r0['camera']and q['fullPose']==r0['fullPose']and q['bones']==r0['bones']and q['visible']==r0['visible'] and len(q['visible'])==17
   assert ca['err']==0 and ca['requested']==ca['pose']==135 and q['guard'] and q['guardInfo']['boneMatch']
   name=f"{yaw}-"+('return' if f['pass']=='return' else f"{f['kind']}-{f['pass']}");raw=(p/(name+'.rgba')).read_bytes();assert S(raw)==ca['sha'] and len(raw)==ca['w']*ca['h']*4
   imgs[name]=np.frombuffer(raw,np.uint8).reshape(ca['h'],ca['w'],4)[:,:,:3]
  stock=imgs[f'{yaw}-stock-id'];cand=imgs[f'{yaw}-candidate-id'];sl=np.all(stock==lat,axis=-1);cl=np.all(cand==lat,axis=-1)
  sb=np.zeros(sl.shape,bool);cb=sb.copy()
  for col in bones:sb|=np.all(stock==col,axis=-1);cb|=np.all(cand==col,axis=-1)
  a=imgs[f'{yaw}-candidate-normal'];b=imgs[f'{yaw}-return'];rtn=int(np.count_nonzero(np.any(a!=b,axis=-1)))
  rows.append({'yaw':yaw,'verifiedFiveRawFrames':True,'matchingCameraRigPose17Muscles':True,'stockLATpixels':int(sl.sum()),'candidateLATpixels':int(cl.sum()),'stockBoneToLATpixels':int((sb&cl).sum()),'stockLATToBonepixels':int((sl&cb).sum()),'candidateReturnChangedPixels':rtn,'candidateCaptureMs':fr[0]['r']['capture']['finish']})
  for j,k in enumerate(['stock','candidate']):
   im=Image.open(p/f'{yaw}-{k}-normal.png').convert('RGB'); im.thumbnail((740,300));montage.paste(im,(j*740+(740-im.width)//2,(len(rows)-1)*330+30));draw.text((j*740+5,(len(rows)-1)*330+5),f'{yaw} degrees | {k}',fill='black')
montage.save(C/'comparison.png')
q={'scope':__doc__,'workflowRun':53056231011,'artifactSHA256':expected,'rows':rows,'views':len(rows),'rawFrames':len(rows)*5,'releaseReady':False}
(D/'full-lat135-native-verification0830.json').write_text(json.dumps(q,indent=2));print(rows)
