"""Independent exact raw-frame and fixed camera/rig verification of optional
culling and bone-only reference. Bone-colored exact matches within an
eroded reference silhouette are a visual proxy, not anatomical bone
penetration or ground-truth tissue segmentation. No device/release claim."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,sys
from PIL import Image,ImageDraw
from scipy.ndimage import binary_erosion
D=Path(sys.argv[1]);P=Path('../grid1000');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(D/'receipt.json'));assert r['complete'] and not r['errors'] and len(r['boneReferences'])==6 and len(r['culling'])==12
rig=next(x['meta']['bones']for x in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']if x['angle']==90)
norm=json.load(open('../render1030/v077-guarded90-1030/normal-proof.json'))
def capture(p,y):
 c=y['capture'];im=np.array(Image.open(D/p).convert('RGBA'));assert im.shape==(c['h'],c['w'],4)and H(im[::-1].tobytes())==c['sha'] and c['err']==0 and not c['software'] and not c['webgl2'];return im
def diff(a,b):return int(np.any(a!=b,axis=-1).sum())
rows=[];mont=[]
for view in ['oblique','default315','lateral']:
 br=next(q for q in r['boneReferences']if q['view']==view and 'mode'not in q);st=next(q for q in r['boneReferences']if q['view']==view and q.get('mode')=='stock')
 assert br['stats']['bone']>0 and br['stats']['skipped']>0 and not br['stats']['cullEnabled']
 bone=capture('bone-'+view+'.png',br['r']);stock=capture('stock-'+view+'.png',st['r'])
 assert br['r']['bones']==st['r']['bones']==rig and br['r']['camera']==st['r']['camera']
 # Filter to clearly pale non-background pixels on the bone-only reference,
 # avoiding edges and cyan cartilage; exact RGB overlap with actual scene.
 rgb=bone[:,:,:3].astype(int);pale=(rgb[:,:,0]>=rgb[:,:,1])&(rgb[:,:,1]>=rgb[:,:,2])&(rgb[:,:,0]>65)&(rgb[:,:,1]>45)&(rgb[:,:,0]-rgb[:,:,1]<45)
 mask=binary_erosion(pale,structure=np.ones((3,3),bool))
 if view=='oblique':
  roi=np.zeros_like(mask);roi[270:620,195:480]=True;mask &= roi
 elif view=='lateral':
  roi=np.zeros_like(mask);roi[260:620,190:500]=True;mask &= roi
 def exposed(im):return int((mask&np.all(bone==im,axis=2)).sum())
 o={'view':view,'referencePaleInteriorPixels':int(mask.sum()),'stockMatchedBonePixels':exposed(stock),'stockFinishMs':st['r']['capture']['finish'],'modes':[]}
 overlay=np.zeros_like(stock);overlay[:]=stock;overlay[mask&np.all(bone==stock,axis=2),:3]=[0,255,140]
 mont.extend([(view+' stock',stock),(view+' bone-only',bone)])
 for mode in ['fixed','slide']:
  frames=[]
  for cull in [False,True]:
   q=next(x for x in r['culling']if x['view']==view and x['mode']==mode and x['cull']==cull);y=q['r'];assert y['bones']==rig and y['camera']==st['r']['camera'] and y['guardInfo']['boneMatch'] and y['guardInfo']['boneMaxDiff']==0 and len(y['visible'])==17 and y['draws']==[{'kind':'lat','mode':'dynamic','indexCount':674910*3}]
   src=P/('part90-fixed'if mode=='fixed'else 'part90-guarded-slide');a=json.load(open(src/'receipt.json'))
   assert q['highSHA']==a['highSHA'] and q['lowSHA']==a['lowSHA'] and q['decodedSHA']==a['decodedSHA'] and q['indexSHA']==a['facesSHA'] and q['normalSHA']==next(x['sha']for x in norm['rows']if x['mode']==mode)
   assert q['stats']['culled']>0 if cull else q['stats']['culled']==0
   assert not q['stats']['cullEnabled']
   im=capture(view+'-'+mode+'-'+('cull'if cull else 'normal')+'.png',y);frames.append((q,im))
  normal,culled=frames;d=diff(normal[1],culled[1]);o['modes'].append({'mode':mode,'normalBonePixels':exposed(normal[1]),'culledBonePixels':exposed(culled[1]),'normalFinishMs':normal[0]['r']['capture']['finish'],'culledFinishMs':culled[0]['r']['capture']['finish'],'normalRGBA':normal[0]['r']['capture']['sha'],'culledRGBA':culled[0]['r']['capture']['sha'],'changedPixels':d,'exactPixelEquality':d==0})
  mont.extend([(view+' '+mode,normal[1]),(view+' '+mode+' cull',culled[1])])
 rows.append(o)
M=Image.new('RGB',(6*250,3*230),'white');dr=ImageDraw.Draw(M)
for i,(label,im) in enumerate(mont):
 p=Image.fromarray(im).convert('RGB');p.thumbnail((250,210));x=i%6*250;y=i//6*230;M.paste(p,(x,y+20));dr.text((x+3,y+3),label,fill='black')
M.save(D/'bone-culling-montage.jpg',quality=90)
q={'scope':__doc__,'rows':rows,'allCullingExact':all(x['exactPixelEquality']for r in rows for x in r['modes']),'rawFramesVerified':18,'releaseReady':False};(D/'culling-proof1030.json').write_text(json.dumps(q,indent=2));print(q)
