"""Raw pixel/actual pose/normal verification of 0/30/60/90 same-body
upper trapezius trials in ordinary WebKit. Visual proxies only."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-proof1430.json'));assert r['complete']and not r['errors']and len(r['frames'])==24 and len(n['rows'])==4
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(a[::-1].tobytes())==c['sha'] and a.shape==(c['h'],c['w'],4) and c['err']==0 and not c['software'] and not c['webgl2'] and len(x['visible'])==17
 if x['angle'] in [0,30,60,90]:assert x['bones']==m['rig'][str(x['angle'])]and x['guard']
 else:assert not x['guard']and not x['draws']
 frames.append(a)
for i,j in [(1,20),(13,21),(22,23)]:assert r['frames'][i]['capture']['sha']==r['frames'][j]['capture']['sha'] and np.array_equal(frames[i],frames[j])
M=Image.new('RGB',(6*300,4*298),'white');dr=ImageDraw.Draw(M);rows=[]
pairs=[(a,y)for a in [30,60,90] for y in [315,270,225]]+[(0,315)]
for ix,(angle,yaw) in enumerate(pairs):
 i=2*ix;stock,img=frames[i:i+2];s,t=r['frames'][i:i+2]
 assert (s['yaw'],s['angle'],s['mode'])==(yaw,angle,'stock') and (t['yaw'],t['angle'],t['mode'])==(yaw,angle,'sampled')
 for k in ['camera','bones','fullPose','visible']:assert s[k]==t[k]
 assert not s['draws'] and len(t['draws'])==1 and t['draws'][0]['angle']==angle
 for j,u in enumerate([stock,img]):
  X=Image.fromarray(u).convert('RGB');X.thumbnail((300,278));x=(ix%3*2+j)*300;y=(ix//3)*298;M.paste(X,(x,y+20));dr.text((x+4,y+4),f'{angle}/{yaw} '+['stock','sampled'][j],fill='black')
 bg=stock[0,0,:3].astype(int);mask=lambda x:np.max(np.abs(x[:,:,:3].astype(int)-bg),axis=2)>12
 a=mask(stock);b=mask(img);diff=np.abs(img[:,:,:3].astype(int)-stock[:,:,:3].astype(int))
 rows.append({'angle':angle,'yaw':yaw,'pixelsChanged':int(np.any(img!=stock,axis=2).sum()),'meanAbsRGB':float(diff.mean()),'foregroundAdded':int((b&~a).sum()),'foregroundRemoved':int((a&~b).sum()),'backgroundColor':bg.tolist()})
M.save(D/'trap-lower-montage1430.jpg',quality=93)
(D/'trap-lower-actual-proof1430.json').write_text(json.dumps({'scope':__doc__,'rawFramesVerified':24,'normalRows':4,'sameBodyRigCamera':True,'exactRepeatAndStockGuard':True,'rows':rows,'releaseReady':False},indent=2));print(rows)
