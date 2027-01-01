"""Verify exact native measured135 incremental shoulder diagnostic. Registered
existing exact fields only; count visible bone ID transitions against same rig
and camera, inspect normal images. No new source owner, clinical or release claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
D=Path('research/20270101-0900');C=Path(sys.argv[1]);arts=json.load(open(C/'artifacts.json'));m=json.load(open('research/20270101-0630/middle-crease-d3-payload-manifest0630.json'));H=lambda b:hashlib.sha256(b).hexdigest()
states=['stock','upper135','upper-middle135','three-traps135','clear135'];expected=[[],['v59TrapUpper'],['v59TrapUpper','v59TrapMiddle'],['v59TrapUpper','v59TrapMiddle','v59TrapLower'],['v59TrapUpper','v59TrapMiddle','v59TrapLower','v60DeltMid','v60DeltPost']];rows=[];pics=[]
for art in arts:
 g=art['group'];p=C/g;assert 'sha256:'+H((C/(g+'.zip')).read_bytes())==art['digest'];q=json.load(open(p/'receipt.json'));assert q['complete'] and not q['errors']
 assert len(q['uploads'])==len(m['rows'])==6
 for r in q['uploads']:
  a=next(x for x in m['rows']if x['kind']==r['kind'] and x['mode']==r['mode'])
  for k,v in a.items():assert r[k]==v
  assert r['actualHighSHA']==a['highSHA'] and r['actualLowSHA']==a['lowSHA'] and r['actualFacesSHA']==a['facesSHA'] and r['actualNormalSHA']
 legend=q['legend'];allBones={k:v for k,v in legend.items()if k.startswith('bone:')};shoulder={k:v for k,v in allBones.items()if k.startswith('bone:right:')and k.split(':')[-1] in ['clavicle','scapula','humerus']}
 muscleColors={k:v for k,v in legend.items()if k.startswith('muscle:right:') and k.split(':')[-1] in expected[-1]}
 for yaw in sorted({f['yaw']for f in q['frames']}):
  fs=[f for f in q['frames']if f['yaw']==yaw];assert len(fs)==11;ref=fs[0];imgs={};normal={}
  for f in fs:
   ca=f['capture'];raw=(p/(f['name']+'.rgba')).read_bytes();assert H(raw)==ca['sha'] and len(raw)==ca['w']*ca['h']*4
   for k in ['camera','bones','fullPose','visible']:assert f[k]==ref[k]
   assert f['bones']==m['rig']['135'] and len(f['visible'])==17 and ca['err']==0 and f['fullPose']['elev']==135 and f['fullPose']['plane']==90 and not ca['software'] and not ca['webgl2']
   state=f['mode'];assert sorted(d['kind']for d in f['draws'])==sorted(expected[states.index(state)]) and f['guard']==(state!='stock')
   im=np.frombuffer(raw,'u1').reshape(ca['h'],ca['w'],4)[:,:,:3]
   if f['pass']=='identifier':imgs[state]=im
   elif f['pass']=='normal':normal[state]=im
   else:assert f['pass']=='return' and state=='upper-middle135' and np.array_equal(im,normal[state])
  assert len(imgs)==len(normal)==5
  masks={}
  for state,img in imgs.items():
   masks[state]={k:np.all(img==np.array(col),axis=-1)for k,col in {**shoulder,**muscleColors}.items()}
  trans=[]
  for i,(a,b)in enumerate(zip(states,states[1:])):
   A=masks[a];B=masks[b];bb={}
   for bone in shoulder:
    old=A[bone];new=B[bone];bb[bone]={'old':int(old.sum()),'new':int(new.sum()),'newBone':int((new&~old).sum()),'coveredBone':int((old&~new).sum()),'boneToNamedMuscle':{k:int((old&B[k]).sum())for k in muscleColors},'namedMuscleToBone':{k:int((A[k]&new).sum())for k in muscleColors}}
   trans.append({'from':a,'to':b,'bones':bb,'normalChangedPixels':int(np.any(normal[a]!=normal[b],axis=-1).sum())})
  rows.append({'yaw':yaw,'group':g,'frames':len(fs),'matchedRigCamera17MusclesReturn':True,'transitions':trans})
  pics.append((yaw,p))
mont=Image.new('RGB',(330*5,300*len(pics)),'white');dr=ImageDraw.Draw(mont)
for i,(yaw,p)in enumerate(pics):
 for j,state in enumerate(states):
  im=Image.open(p/f'shoulder-{yaw}-{state}-normal.png').convert('RGB');im.thumbnail((328,275));mont.paste(im,(330*j+(330-im.width)//2,300*i+20));dr.text((330*j+3,300*i+4),f'{yaw} | {state}',fill='black')
mont.save(C/'comparison.jpg',quality=85)
q={'scope':__doc__,'artifacts':arts,'rows':rows,'views':len(rows),'rawFrames':sum(x['frames']for x in rows),'complete':len(rows)==4,'releaseReady':False}
(D/'shoulder-incremental-verification0900.json').write_text(json.dumps(q,indent=2))
for x in rows:
 print(x['yaw'],[(t['to'],[(k.split(':')[-1],v['old'],v['new'])for k,v in t['bones'].items()])for t in x['transitions']],flush=True)
