"""Matched actual raw WebKit LAT-only vs LAT+separate serratus display
at identical measured90 rig/cameras. Independent normal and source hashes,
raw captures, exact stock unsupported-pose guard. No device, contact,
clinical or complete motion acceptance."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys
from PIL import Image,ImageDraw
from scipy.ndimage import binary_erosion
D,C,L,S=map(Path,sys.argv[1:5]);mode=sys.argv[5];H=lambda b:hashlib.sha256(b).hexdigest();q=json.load(open(D/'receipt.json'));n=json.load(open(D/'normal-proof1300.json'));lat=json.load(open(L/'receipt.json'));ser=json.load(open(S/'receipt.json'));assert q['complete'] and not q['errors']and not q['releaseReady']and n['mode']==mode and n['frames']==7
rig={a['angle']:a['meta']['bones']for a in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']}
def raw(name,r):
 x=np.asarray(Image.open(D/(name+'.png')).convert('RGBA'));c=r['capture'];assert x.shape==(c['h'],c['w'],4)and H(x[::-1].tobytes())==c['sha'] and c['err']==0;return x
def check(x,both):
 a=x['r'];assert x['mode']==mode and x['angle']==90 and x['normalSHA']==n['latNormalSHA'] and a['guard']and a['guardInfo']['boneMatch']and a['guardInfo']['boneMaxDiff']==0 and a['bones']==rig[90]and len(a['visible'])==17 and not a['capture']['software']and not a['capture']['webgl2']
 assert x['decodedSHA']==lat['decodedSHA']and x['highSHA']==lat['highSHA']and x['lowSHA']==lat['lowSHA']and x['indexSHA']==lat['facesSHA'];assert a['capture']['pose']==90
 expected=[{'kind':'lat','mode':'dynamic','indexCount':3*lat['childFaces']}]
 if both:
  expected.append({'kind':'serratus','mode':'dynamic','indexCount':3*ser['childFaces']});s=x['serratus'];assert s['actualHighSHA']==ser['highSHA']and s['actualLowSHA']==ser['lowSHA']and s['actualIndexSHA']==ser['facesSHA']and s['actualNormalSHA']==n['serratusNormalSHA']
 assert sorted(a['draws'],key=lambda x:x['kind'])==sorted(expected,key=lambda x:x['kind'])
prior=json.load(open('research/20261231-1230/coarsecover-actual-proof1230.json'));prior0=next(a['actual']['rows']for a in prior['rows']if a['mode']==mode);rows=[];M=Image.new('RGB',(3*370,3*330),'white');dr=ImageDraw.Draw(M)
for i,view in enumerate(['lateral','oblique','default315']):
 a=next(x for x in q['frames']if x['view']==view and not x['both']);b=next(x for x in q['frames']if x['view']==view and x['both']);check(a,False);check(b,True)
 for k in ['camera','fullPose','bones','visible']:assert a['r'][k]==b['r'][k]
 assert a['r']['capture']['sha']==next(x['commonRGBA']for x in prior0 if x['view']==view and not x['control'])
 aa=raw(view+'-lat-only',a['r']);bb=raw(view+'-both',b['r']);bone=np.asarray(Image.open(C/('bone-'+view+'.png')).convert('RGBA'));stock=np.asarray(Image.open(C/('stock-'+view+'.png')).convert('RGBA'));rgb=bone[:,:,:3].astype(int);pale=(rgb[:,:,0]>=rgb[:,:,1])&(rgb[:,:,1]>=rgb[:,:,2])&(rgb[:,:,0]>65)&(rgb[:,:,1]>45)&(rgb[:,:,0]-rgb[:,:,1]<45);mask=binary_erosion(pale,structure=np.ones((3,3),bool))
 if view=='oblique':roi=np.zeros_like(mask);roi[270:620,195:480]=True;mask&=roi
 elif view=='lateral':roi=np.zeros_like(mask);roi[260:620,190:500]=True;mask&=roi
 else:pass
 base=mask&np.all(bone==stock,axis=2);x=mask&np.all(bone==aa,axis=2);y=mask&np.all(bone==bb,axis=2);d=np.abs(aa[:,:,:3].astype(np.int16)-bb[:,:,:3].astype(np.int16));rows.append({'mode':mode,'view':view,'latOnlyExtraPaleBonePixels':int((x&~base).sum()),'bothExtraPaleBonePixels':int((y&~base).sum()),'newComparedLAT':int((y&~x).sum()),'clearedComparedLAT':int((x&~y).sum()),'meanAbsRGB':float(d.mean())})
 for j,(im,label)in enumerate([(stock,'stock'),(aa,'LAT only'),(bb,'LAT + serratus')]):
  v=Image.fromarray(im).convert('RGB');v.thumbnail((370,310));M.paste(v,(370*j,330*i+20));dr.text((370*j+3,330*i+3),mode+' '+view+' '+label,fill='black')
ret=q['returns'];check(ret,True);raw('return-both',ret['r']);assert ret['r']['capture']['sha']==next(x for x in q['frames']if x['view']=='lateral'and x['both'])['r']['capture']['sha']
a,b=q['guards']['a'],q['guards']['c'];assert not a['guard']and not a['draws']and a['capture']['pose']==60 and a['capture']['sha']==b['capture']['sha'];assert np.array_equal(raw('guard',a),raw('stockguard',b));M.save(D/'samebody-montage1300.jpg',quality=93)
out={'scope':__doc__,'mode':mode,'rawFramesVerified':9,'sameRigAndCamera':True,'sameBodyDrawsBoth':True,'unsupportedPoseStockGuardExact':True,'rows':rows,'releaseReady':False};(D/'samebody-proof1300.json').write_text(json.dumps(out,indent=2));print(rows)
